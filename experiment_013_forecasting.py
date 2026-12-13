"""013: chronological RAPT day-ahead forecasts and realised AC scheduling.
Run --self-test, --forecast, then --ac (or --all). No new dependencies.
Boosted regression stumps are implemented in NumPy for educational transparency.
"""

from pathlib import Path
import argparse, copy, hashlib, json
from importlib.metadata import version
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results/experiment_013'
RAW = ROOT / 'data/raw/rapt/data/dfE_300s.hdf'
COLS = ['E_total_cons_power', 'E_prod_power']
TARGETS = ['load_kw', 'pv_kw']


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def complete_days(frame):
    d = frame[COLS].copy()
    d.index = pd.to_datetime(d.index, errors='raise')
    require(d.index.tz is None, 'Expected published naive timestamps; inspect convention')
    require(
        d.index.is_monotonic_increasing and d.index.is_unique,
        'Nonunique/unordered source timestamps',
    )
    days = {}
    rejected = []
    for day, g in d.groupby(d.index.normalize()):
        # Exclude DST-transition dates in Swiss calendar, irrespective of file convention.
        local = day.tz_localize('Europe/Zurich')
        end = (day + pd.Timedelta(days=1)).tz_localize('Europe/Zurich')
        if (
            end - local != pd.Timedelta(days=1)
            or not g.index.equals(pd.date_range(day, periods=288, freq='5min'))
            or not np.isfinite(g.to_numpy(float)).all()
            or (g.to_numpy(float) < 0).any()
        ):
            rejected.append(str(day.date()))
            continue
        vals = g.to_numpy(float) / 1000
        q = vals.reshape(96, 3, 2).mean(axis=1)
        h = vals.reshape(24, 12, 2).mean(axis=1)
        require(
            np.allclose(q.sum(axis=0) / 4, h.sum(axis=0), rtol=0, atol=1e-9),
            'Resampling energy mismatch',
        )
        days[day] = (h, q)
    return days, rejected


def samples(days):
    rows = []
    for day in sorted(days):
        prev = day - pd.Timedelta(days=1)
        week = day - pd.Timedelta(days=7)
        if prev not in days or week not in days:
            continue
        a, b = days[prev][0], days[week][0]
        h = days[day][0]
        for k in range(24):
            phase = 2 * np.pi * k / 24
            year = 2 * np.pi * (day.dayofyear - 1) / 365.25
            weekphase = 2 * np.pi * day.dayofweek / 7
            row = dict(
                date=day.date().isoformat(),
                hour=k,
                latest_feature_date=prev.date().isoformat(),
                load_kw=h[k, 0],
                pv_kw=h[k, 1],
                lag1_load=a[k, 0],
                lag1_pv=a[k, 1],
                lag7_load=b[k, 0],
                lag7_pv=b[k, 1],
                prev_mean_load=a[:, 0].mean(),
                prev_mean_pv=a[:, 1].mean(),
                sin_hour=np.sin(phase),
                cos_hour=np.cos(phase),
                sin_year=np.sin(year),
                cos_year=np.cos(year),
                sin_week=np.sin(weekphase),
                cos_week=np.cos(weekphase),
            )
            rows.append(row)
    return pd.DataFrame(rows)


class Linear:
    def fit(self, X, y):
        self.mean = X.mean(0)
        self.std = X.std(0)
        self.std[self.std < 1e-12] = 1
        a = np.c_[np.ones(len(X)), (X - self.mean) / self.std]
        self.coef = np.linalg.lstsq(a, y, rcond=None)[0]
        return self

    def predict(self, X):
        return np.c_[np.ones(len(X)), (X - self.mean) / self.std] @ self.coef


class BoostedStumps:
    """Squared-error gradient boosting with depth-one regression trees.
    Candidate thresholds are training quantiles; fit residual means on each side.
    Fixed hyperparameters, no test-set tuning.
    """

    def __init__(self, n=80, lr=0.1):
        self.n = n
        self.lr = lr

    def fit(self, X, y):
        self.base = float(y.mean())
        self.trees = []
        residual = y - self.base
        splits = []
        for j in range(X.shape[1]):
            order = np.argsort(X[:, j], kind='stable')
            a = X[order, j]
            qs = np.unique(np.quantile(a, np.linspace(0.05, 0.95, 19)))
            k = np.searchsorted(a, qs, side='right')
            ok = (k >= 20) & (k <= len(a) - 20)
            if ok.any():
                splits.append((j, order, qs[ok], k[ok]))
        require(bool(splits), 'No valid tree splits')
        for _ in range(self.n):
            total = residual.sum()
            best = None
            for j, order, qs, k in splits:
                left = np.cumsum(residual[order])[k - 1]
                right = total - left
                gain = left**2 / k + right**2 / (len(y) - k)
                i = int(np.argmax(gain))
                cand = (
                    float(gain[i]),
                    j,
                    float(qs[i]),
                    float(left[i] / k[i]),
                    float(right[i] / (len(y) - k[i])),
                )
                if best is None or cand[0] > best[0]:
                    best = cand
            _, j, q, l, r = best
            self.trees.append((j, q, l, r))
            residual -= self.lr * np.where(X[:, j] <= q, l, r)
        return self

    def predict(self, X):
        pred = np.full(len(X), self.base)
        for j, q, l, r in self.trees:
            pred += self.lr * np.where(X[:, j] <= q, l, r)
        return pred


def metric(y, p):
    e = p - y
    return dict(
        mae_kw=float(np.mean(abs(e))),
        rmse_kw=float(np.sqrt(np.mean(e**2))),
        bias_kw=float(np.mean(e)),
        energy_bias_kwh=float(e.sum()),
    )


def chronological(df):
    dates = sorted(df.date.unique())
    n = len(dates)
    require(n >= 100, 'Too few eligible day-ahead examples')
    cut1 = int(0.6 * n)
    cut2 = int(0.8 * n)
    split = {
        d: 'train' if i < cut1 else 'validation' if i < cut2 else 'test'
        for i, d in enumerate(dates)
    }
    df = df.copy()
    df['split'] = df.date.map(split)
    require(
        (df.latest_feature_date < df.date).all() and df.groupby('date').size().eq(24).all(),
        'Forecast leakage or incomplete days',
    )
    return df


def fit_models(df):
    features = [
        c for c in df if c not in ['date', 'hour', 'latest_feature_date', 'split'] + TARGETS
    ]
    train = df[df.split == 'train']
    X = train[features].to_numpy(float)
    rows = []
    metrics = []
    winners = {}
    for i, target in enumerate(TARGETS):
        models = {
            'linear': Linear().fit(X, train[target].to_numpy(float)),
            'boosted_stumps': BoostedStumps().fit(X, train[target].to_numpy(float)),
        }
        for split in ('validation', 'test'):
            d = df[df.split == split]
            Z = d[features].to_numpy(float)
            y = d[target].to_numpy(float)
            preds = {
                'persistence': d[['lag1_load', 'lag1_pv'][i]].to_numpy(float),
                **{k: np.maximum(0, m.predict(Z)) for k, m in models.items()},
            }
            for name, yp in preds.items():
                metrics.append(dict(target=target, split=split, model=name, **metric(y, yp)))
                rows.append(
                    pd.DataFrame(
                        dict(
                            date=d.date.to_numpy(),
                            hour=d.hour.to_numpy(),
                            split=split,
                            target=target,
                            model=name,
                            actual_kw=y,
                            predicted_kw=yp,
                        )
                    )
                )
        v = [m for m in metrics if m['target'] == target and m['split'] == 'validation']
        winners[target] = min(v, key=lambda m: m['mae_kw'])['model']
    return pd.concat(rows, ignore_index=True), pd.DataFrame(metrics), winners, features


def self_test():
    rng = np.random.default_rng(42)
    X = rng.normal(size=(500, 3))
    y = 1 + 2 * X[:, 0] - 0.5 * X[:, 1]
    require(np.max(abs(Linear().fit(X, y).predict(X) - y)) < 1e-10, 'Linear fixture failed')
    y = np.where(X[:, 0] > 0, 2.0, 0.0) + np.where(X[:, 1] > 0, 1.0, 0.0)
    p = BoostedStumps().fit(X, y).predict(X)
    require(metric(y, p)['rmse_kw'] < 0.4, 'Boosting fixture failed')
    idx = pd.date_range('2017-01-01', periods=288 * 115, freq='5min')
    d = pd.DataFrame(
        {COLS[0]: 500 + 100 * np.sin(np.arange(len(idx)) / 20), COLS[1]: 200}, index=idx
    )
    days, _ = complete_days(d)
    df = chronological(samples(days))
    pred, met, win, _ = fit_models(df)
    require(
        len(met) == 12 and (df.latest_feature_date < df.date).all() and len(win) == 2,
        'Chronology/model fixture failed',
    )
    print('013 SELF-TEST PASSED: linear fit, boosting, energy resampling and chronological split')


def forecast():
    require(
        not (OUT / 'forecast').exists(),
        'Forecast output already exists; preserve it before re-running',
    )
    days, rejected = complete_days(pd.read_hdf(RAW, key='data'))
    df = chronological(samples(days))
    pred, met, win, features = fit_models(df)
    folder = OUT / 'forecast'
    folder.mkdir(parents=True)
    df.to_csv(folder / 'samples.csv', index=False)
    pred.to_csv(folder / 'predictions.csv', index=False)
    met.to_csv(folder / 'metrics.csv', index=False)
    train = df[df.split == 'train']
    dates = sorted(df[df.split == 'test'].date.unique())
    # fixed positions, not error-based
    acdates = [dates[i] for i in sorted(set([0, len(dates) // 2, len(dates) - 1]))]
    split = df.groupby('split').date.agg(['min', 'max', 'nunique']).to_dict('index')
    meta = dict(
        source_sha256=sha(RAW),
        dataset='RAPT House E, author-preprocessed',
        doi='https://doi.org/10.5281/zenodo.3581895',
        features=features,
        splits=split,
        models=win,
        ac_dates=acdates,
        train_mean_daily_kwh={c: float(train.groupby('date')[c].sum().mean()) for c in TARGETS},
        rejected_days=rejected,
        method='Day-ahead hourly forecasts at calendar midnight; lag-1 and lag-7 complete days only; no target-day observations used as predictors; validation MAE selects model independently for each target; frozen training models; prior-day observations available during test. Naive supplied calendar labels; DST transition dates excluded, no summer timezone assertion. No weather forecasts. Boosted stumps: 80 trees, learning rate .1, training quantile split candidates.',
    )
    (folder / 'provenance.json').write_text(json.dumps(meta, indent=2))
    print('Chronological splits:', split)
    print('Selected models:', win)
    print(met.to_string(index=False))
    print('AC test dates:', acdates)
    print('EXPERIMENT 013 FORECAST COMPLETE')


def transfer(net, tables, shape, cal, core):
    # Calibration is independent of target-day actual energy. Limit PV to fixed capacity.
    p = tables['load', 'p_mw']
    q = tables['load', 'q_mvar']
    g = tables['sgen', 'p_mw']
    homes = net.load.index[
        net.load.in_service & net.load.profile.astype(str).str.upper().str.startswith('H0')
    ]
    pv = net.sgen.index[
        net.sgen.in_service & net.sgen.profile.astype(str).str.upper().str.startswith('PV')
    ]
    if len(pv) == 0 and 'type' in net.sgen:
        pv = net.sgen.index[
            net.sgen.in_service
            & net.sgen.type.astype(str).str.lower().isin(['pv', 'solar', 'photovoltaic'])
        ]
    require(
        len(homes) > 0 and len(pv) > 0 and min(cal.values()) > 0, 'Invalid transfer calibration'
    )
    clipped = 0.0
    for i in homes:
        p[i] = shape[:, 0] * p[i].sum() * 0.25 / cal['load_kw']
        q[i] = shape[:, 0] * q[i].sum() * 0.25 / cal['load_kw']
    for i in pv:
        raw = shape[:, 1] * g[i].sum() * 0.25 / cal['pv_kw']
        rating = float(net.sgen.at[i, 'sn_mva'])
        scale = float(net.sgen.at[i, 'scaling'])
        # If no finite nameplate, fixed reference-day generation peak is a conservative proxy.
        limit = (
            rating / scale
            if np.isfinite(rating) and rating > 0 and scale > 0
            else float(g[i].max())
        )
        require(limit > 0, 'No positive PV rating proxy')
        g[i] = np.minimum(raw, limit)
        clipped += float(np.maximum(raw - limit, 0).sum() * 0.25 * 1000 * scale)
    return clipped


def ac():
    import pandapower as pp, simbench as sb
    import benchmark_native_study as core
    import experiment_011_combined as comb

    folder = OUT / 'ac'
    require(not folder.exists(), 'AC outputs already exist; preserve before rerunning')
    f = OUT / 'forecast'
    meta = json.loads((f / 'provenance.json').read_text())
    require(sha(RAW) == meta['source_sha256'], 'Source changed since forecasting')
    days, _ = complete_days(pd.read_hdf(RAW, key='data'))
    predictions = pd.read_csv(f / 'predictions.csv')
    cal = meta['train_mean_daily_kwh']
    tout = core.OUTDOOR.copy()
    net = sb.get_simbench_net(core.CODE)
    native, _ = core.native_profiles(net, sb, 33)
    buses = [7, 10, 12]
    require(set(buses) <= set(net.bus.index), 'DER buses missing')
    folder.mkdir(parents=True)
    summaries = []
    failures = []
    for date in meta['ac_dates']:
        day = pd.Timestamp(date)
        truth = days[day][1]
        times = pd.date_range(day, periods=96, freq='15min')
        actual_net = copy.deepcopy(net)
        actual_tables = {k: v.copy() for k, v in native.items()}
        acclip = transfer(actual_net, actual_tables, truth, cal, core)
        actual = comb.AggregateGrid(core.Grid(actual_net, pp, actual_tables, buses), 1.0)
        modes = {'perfect_foresight': truth, 'perfect_hourly': np.repeat(days[day][0], 4, axis=0)}
        for label, models in [
            ('persistence', {c: 'persistence' for c in TARGETS}),
            ('validation_selected', meta['models']),
        ]:
            cols = []
            for c in TARGETS:
                d = predictions[
                    (predictions.date == date)
                    & (predictions.target == c)
                    & (predictions.model == models[c])
                    & (predictions.split == 'test')
                ].sort_values('hour')
                require(
                    len(d) == 24 and np.array_equal(d.hour, np.arange(24)), 'Missing forecast hours'
                )
                cols.append(d.predicted_kw.to_numpy())
            modes[label] = np.repeat(np.column_stack(cols), 4, axis=0)
        for label, shape in modes.items():
            try:
                pn = copy.deepcopy(net)
                pt = {k: v.copy() for k, v in native.items()}
                pclip = transfer(pn, pt, shape, cal, core)
                planning = comb.AggregateGrid(core.Grid(pn, pp, pt, buses), 1.0)
                fixed = core.uncontrolled(tout)
                base = np.array(
                    [planning.solve(h, np.zeros(3), 0.0, hourly=True)[0] for h in range(24)]
                )
                anchor, _ = comb.optimise(planning, tout, fixed, base, 'independent', 1.0)
                best = None
                for i in range(3):
                    s, slack = comb.optimise(
                        planning, tout, anchor, base, 'network', 1.0, trust=20 if i < 2 else 10
                    )
                    planned = comb.evaluate(planning, s, tout, label, times, pp)
                    key = comb.select_key(planned, 1.0, 'network')
                    if best is None or key < best[0]:
                        best = (key, s, planned, slack, i + 1)
                    if not planned.converged.all():
                        break
                    anchor = s
                _, s, planned, slack, it = best
                realised = comb.evaluate(actual, s, tout, label, times, pp)
                audit, sched = comb.audit_schedule(s, tout, 1.0, label, buses)
                from experiment_011_stress_screen import classify

                ps = classify(planned)
                rs = classify(realised)
                rec = dict(
                    date=date,
                    method=label,
                    planned_status=ps['status'],
                    selected_iteration=it,
                    lp_slack=slack,
                    actual_pv_clipped_kwh=acclip,
                    planning_pv_clipped_kwh=pclip,
                    **rs
                )
                if realised.converged.all():
                    rec['realised_score'] = comb.objective(realised, 1.0)
                if planned.converged.all():
                    rec['planned_score'] = comb.objective(planned, 1.0)
                summaries.append(rec)
                d = folder / date / label
                d.mkdir(parents=True)
                realised.to_csv(d / 'realised_ac.csv', index=False)
                planned.to_csv(d / 'planned_ac.csv', index=False)
                pd.DataFrame(sched).to_csv(d / 'device_schedule.csv', index=False)
                pd.DataFrame([audit]).to_csv(d / 'device_audit.csv', index=False)
                print(
                    date,
                    label,
                    rs['status'],
                    rs['observed_peak_import_kw'],
                    rs['observed_peak_export_kw'],
                    flush=True,
                )
            except (RuntimeError, pp.auxiliary.LoadflowNotConverged) as exc:
                failures.append(dict(date=date, method=label, error=str(exc)))
                print('FAILED', date, label, str(exc), flush=True)
    df = pd.DataFrame(summaries)
    if not df.empty:
        for date, g in df.groupby('date'):
            good = g[g.converged_quarters == 96]
            for col in ('native_load_kwh', 'sgen_kwh'):
                if len(good):
                    require(
                        np.ptp(good[col].to_numpy(float)) < 1e-5,
                        'Realised profiles differ between methods',
                    )
        if 'realised_score' in df:
            oracle = df[df.method == 'perfect_hourly'].set_index('date').realised_score
            df['score_difference_vs_hourly_oracle'] = df.realised_score - df.date.map(oracle)
    df.to_csv(folder / 'summary.csv', index=False)
    pd.DataFrame(failures, columns=['date', 'method', 'error']).to_csv(
        folder / 'failures.csv', index=False
    )
    (folder / 'provenance.json').write_text(
        json.dumps(
            dict(
                forecast_metadata_sha256=sha(f / 'provenance.json'),
                calibration=cal,
                objective_export_weight=1.0,
                network=core.CODE,
                reference_native_day=33,
                method='Train-only household mean energy calibration to fixed native reference element energies. No actual-day normalization. PV clipping to fixed rating or reference peak proxy. Actual quarter-hour profiles used only for realised evaluation and hindsight comparator. Forecast hourly values held constant over four quarters. Perfect-hourly comparator uses the same temporal resolution, perfect-foresight comparator uses actual quarter-hour profiles. Nonresidential native load fixed, synthetic temperature and hypothetical devices. Perfect foresight uses same local algorithm, not global optimum. Three test dates fixed by chronological positions; no operational deployment claim.',
            ),
            indent=2,
        )
    )
    print(
        df.reindex(
            columns=[
                'date',
                'method',
                'status',
                'violation_quarters',
                'observed_peak_import_kw',
                'observed_peak_export_kw',
                'realised_score',
            ]
        ).to_string(index=False)
    )
    print('EXPERIMENT 013 AC COMPLETE | completed:', len(df), 'failures:', len(failures))
    require(
        not failures and len(df) == 12, 'Some AC comparisons failed; review saved failure table'
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--self-test', action='store_true')
    g.add_argument('--forecast', action='store_true')
    g.add_argument('--ac', action='store_true')
    g.add_argument('--all', action='store_true')
    a = p.parse_args()
    if a.self_test:
        self_test()
        return
    if a.forecast or a.all:
        forecast()
    if a.ac or a.all:
        ac()


if __name__ == '__main__':
    main()
