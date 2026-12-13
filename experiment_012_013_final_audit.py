"""Read-only audit of the saved 012 and 013 results. No AC reruns or model fitting."""

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
S = ROOT / 'results/experiment_012'
F = ROOT / 'results/experiment_013/forecast'
A = ROOT / 'results/experiment_013/ac'


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def near(a, b, msg, tol=1e-7):
    check(np.allclose(a, b, rtol=0, atol=tol, equal_nan=False), msg)


def state_audit():
    t = pd.read_csv(S / 'trials.csv')
    summary = pd.read_csv(S / 'summary.csv')
    meta = json.loads((S / 'provenance.json').read_text())
    check(meta['trials_per_snapshot'] == 10, 'Expected 10 replicates per snapshot')
    check(
        len(t) == 305 and not t.duplicated(['network', 'slot', 'trial', 'case']).any(),
        '012 trial completeness',
    )
    check(
        set(zip(t.network, t.slot))
        == {('synthetic', 0), *[('SimBench', i) for i in (0, 48, 76, 92)]},
        'Snapshot mismatch',
    )
    clean = t[t.case == 'noiseless']
    noisy = t[t.trial >= 0]
    good = t[t.status == 'ESTIMATED']
    check(
        len(clean) == 5 and len(noisy) == 300 and (clean.status == 'ESTIMATED').all(),
        'Noiseless gate',
    )
    check(clean.vm_rmse_pu.max() < 1e-7 and clean.angle_rmse_deg.max() < 1e-5, 'Noiseless errors')
    check(
        (good.initial_rank == good.states).all() and (good.final_rank == good.states).all(),
        'Rank mismatch',
    )
    check(
        np.isfinite(good[['vm_mae_pu', 'vm_rmse_pu', 'angle_mae_deg', 'angle_rmse_deg']])
        .all()
        .all(),
        'Nonfinite estimated errors',
    )
    expected = {'synthetic': (10, 10, 9, 0, 10, 10), 'SimBench': (40, 40, 8, 0, 40, 40)}
    cases = [
        'full',
        'no_current',
        'random_missing_35pct',
        'voltage_only',
        'bad_data_raw',
        'bad_data_screened',
    ]
    check(
        len(summary) == 12 and not summary.duplicated(['network', 'case']).any(),
        '012 summary completeness',
    )
    for network, counts in expected.items():
        for case, count in zip(cases, counts):
            d = noisy[(noisy.network == network) & (noisy.case == case)]
            g = d[d.status == 'ESTIMATED']
            row = summary[(summary.network == network) & (summary.case == case)].iloc[0]
            check(
                len(d) == (10 if network == 'synthetic' else 40)
                and len(g) == count
                and row.estimated == count
                and row.trials == len(d),
                '012 trial/summary mismatch',
            )
            if len(g):
                for col in ['vm_mae_pu', 'vm_rmse_pu', 'angle_rmse_deg']:
                    near(g[col].mean(), row['mean_' + col], f'012 {network} {case} {col}')
            if case == 'voltage_only':
                check(
                    (d.status == 'RANK_DEFICIENT_AT_INITIAL_STATE').all(), 'Voltage-only rank gate'
                )
            if case == 'bad_data_screened':
                check(
                    (d.removed_index == d.injected_index).all()
                    and row.correct_identifications == len(d),
                    'Bad-data identification mismatch',
                )
    print(
        '012:',
        len(t),
        'records;',
        len(clean),
        'noiseless recoveries;',
        len(good),
        'total successful estimates',
    )
    print(
        '  Noiseless max voltage RMSE:',
        clean.vm_rmse_pu.max(),
        'max angle RMSE:',
        clean.angle_rmse_deg.max(),
    )
    print(
        '  Missing-data status counts:',
        noisy[noisy.case == 'random_missing_35pct'].groupby(['network', 'status']).size().to_dict(),
    )


def forecast_audit():
    s = pd.read_csv(F / 'samples.csv')
    p = pd.read_csv(F / 'predictions.csv')
    m = pd.read_csv(F / 'metrics.csv')
    meta = json.loads((F / 'provenance.json').read_text())
    check(
        len(s) == 22512
        and s.groupby('date').size().eq(24).all()
        and not s.duplicated(['date', 'hour']).any(),
        'Forecast sample completeness',
    )
    check((s.latest_feature_date < s.date).all(), 'Feature chronology')
    check(
        s.groupby('date').hour.apply(lambda x: sorted(x) == list(range(24))).all(),
        'Incomplete forecast hours',
    )
    counts = s.groupby('split').date.nunique().to_dict()
    check(counts == {'train': 562, 'validation': 188, 'test': 188}, 'Split counts')
    dates = {k: set(v.date) for k, v in s.groupby('split')}
    check(
        max(dates['train']) < min(dates['validation'])
        and max(dates['validation']) < min(dates['test']),
        'Overlapping splits',
    )
    check(
        len(p) == 54144 and not p.duplicated(['date', 'hour', 'target', 'model', 'split']).any(),
        'Forecast prediction completeness',
    )
    check(
        len(m) == 12 and not m.duplicated(['target', 'split', 'model']).any(),
        'Forecast metrics completeness',
    )
    check(
        np.isfinite(p[['actual_kw', 'predicted_kw']]).all().all()
        and (p[['actual_kw', 'predicted_kw']] >= 0).all().all(),
        'Invalid predictions',
    )
    for (target, split, model), g in p.groupby(['target', 'split', 'model']):
        check(len(g) == 4512 and set(g.date) == dates[split], 'Prediction dates mismatch')
        joined = g.merge(
            s[['date', 'hour', 'split', target]],
            on=['date', 'hour', 'split'],
            validate='one_to_one',
        )
        check(len(joined) == len(g), 'Prediction/sample alignment')
        near(joined.actual_kw, joined[target], 'Actual target mismatch')
        e = g.predicted_kw - g.actual_kw
        row = m[(m.target == target) & (m.split == split) & (m.model == model)].iloc[0]
        near(
            [e.abs().mean(), np.sqrt(np.mean(e**2)), e.mean(), e.sum()],
            row[['mae_kw', 'rmse_kw', 'bias_kw', 'energy_bias_kwh']].to_numpy(float),
            'Metric recalculation',
            1e-6,
        )
    for target, model in meta['models'].items():
        v = m[(m.target == target) & (m.split == 'validation')]
        check(v.loc[v.mae_kw.idxmin(), 'model'] == model, 'Model selection mismatch')
        near(
            s[s.split == 'train'].groupby('date')[target].sum().mean(),
            meta['train_mean_daily_kwh'][target],
            'Training calibration mismatch',
        )
    check(
        meta['models'] == {'load_kw': 'linear', 'pv_kw': 'persistence'},
        'Unexpected selected models',
    )
    check(
        meta['ac_dates'] == ['2019-01-21', '2019-04-28', '2019-07-30']
        and set(meta['ac_dates']) <= dates['test'],
        'AC date mismatch',
    )
    print(
        '013 forecasting:',
        counts,
        'prediction rows:',
        len(p),
        'metrics:',
        len(m),
        'selected:',
        meta['models'],
    )
    return meta


def ac_audit(meta):
    import benchmark_native_study as core

    summary = pd.read_csv(A / 'summary.csv')
    failures = pd.read_csv(A / 'failures.csv')
    acmeta = json.loads((A / 'provenance.json').read_text())
    check(
        acmeta['forecast_metadata_sha256']
        == hashlib.sha256((F / 'provenance.json').read_bytes()).hexdigest(),
        'Forecast provenance mismatch',
    )
    check(acmeta['objective_export_weight'] == 1.0, 'Objective weight mismatch')
    methods = {'perfect_foresight', 'perfect_hourly', 'persistence', 'validation_selected'}
    check(
        len(summary) == 12 and not summary.duplicated(['date', 'method']).any() and failures.empty,
        'AC comparisons incomplete',
    )
    maxima = {'planned': [0.0, 0.0, 0.0], 'realised': [0.0, 0.0, 0.0]}
    count = {'planned': 0, 'realised': 0}
    violation = {'planned': 0, 'realised': 0}
    for date in meta['ac_dates']:
        ds = summary[summary.date == date]
        check(set(ds.method) == methods, 'Missing AC method')
        ref = None
        for _, row in ds.iterrows():
            folder = A / date / row.method
            d = pd.read_csv(folder / 'device_schedule.csv')
            a = pd.read_csv(folder / 'device_audit.csv')
            check(
                len(d) == 72 and len(a) == 1 and not d.duplicated(['hour', 'bus']).any(),
                'Device records incomplete',
            )
            buses = [7, 10, 12]
            parts = [d[d.bus == b].sort_values('hour') for b in buses]
            check(
                all(z.hour.tolist() == list(range(24)) for z in parts), 'Device bus/hour mismatch'
            )
            ev = np.array([z[['ev_day_kw', 'ev_evening_kw']].to_numpy().T for z in parts])
            hp = np.array([z.hp_kw.to_numpy() for z in parts])
            c = parts[-1].battery_charge_kw.to_numpy()
            dis = parts[-1].battery_discharge_kw.to_numpy()
            tout = parts[-1].outdoor_c.to_numpy()
            e, t = core.states(ev, hp, c, dis, tout)
            for i, z in enumerate(parts):
                near(z.temp_start_c, t[i, :-1], 'Temperature state mismatch')
                near(z.temp_end_c, t[i, 1:], 'Temperature state mismatch')
                near(z.outdoor_c, tout, 'Outdoor temperature mismatch')
                if i < 2:
                    near(
                        z[['battery_charge_kw', 'battery_discharge_kw']],
                        0,
                        'Battery placement mismatch',
                    )
            near(parts[-1].battery_start_kwh, e[:-1], 'Battery state mismatch')
            near(parts[-1].battery_end_kwh, e[1:], 'Battery state mismatch')
            near(a.ev_battery_kwh, 72, 'Device audit EV energy', 1e-5)
            near(a.max_per_ev_energy_error_kwh, 0, 'Device audit per EV', 1e-5)
            for kind in ['planned', 'realised']:
                g = pd.read_csv(folder / f'{kind}_ac.csv').sort_values('slot')
                check(
                    g.slot.tolist() == list(range(96)) and g.converged.all(),
                    f'{date} {row.method} {kind}: incomplete or nonconvergent AC',
                )
                cols = [
                    'p_error_kw',
                    'q_error_kvar',
                    'native_load_kw',
                    'sgen_kw',
                    'import_kw',
                    'export_kw',
                    'loss_kw',
                    'ev_kw',
                    'hp_kw',
                    'charge_kw',
                    'discharge_kw',
                    'min_vm_pu',
                    'max_vm_pu',
                    'max_line_pct',
                    'max_trafo_pct',
                ]
                check(np.isfinite(g[cols]).all().all(), 'Nonfinite AC values')
                v = (
                    (g.min_vm_pu < 0.95 - 1e-8)
                    | (g.max_vm_pu > 1.05 + 1e-8)
                    | (g.max_line_pct > 100 + 1e-6)
                    | (g.max_trafo_pct > 100 + 1e-6)
                )
                check(np.array_equal(v, g.violation), 'Limit classification mismatch')
                for col, val in [
                    ('ev_kw', ev.sum(axis=(0, 1))),
                    ('hp_kw', hp.sum(axis=0)),
                    ('charge_kw', c),
                    ('discharge_kw', dis),
                ]:
                    near(
                        g[col],
                        np.repeat(val, 4),
                        'AC schedule differs from saved device schedule',
                        1e-5,
                    )
                near(0.25 * 0.95 * g.ev_kw.sum(), 72, 'EV energy mismatch', 1e-5)
                balance = (
                    0.25
                    * (
                        g.import_kw
                        + g.sgen_kw
                        - g.export_kw
                        - g.native_load_kw
                        - g.ev_kw
                        - g.hp_kw
                        - g.loss_kw
                        - 0.05 * g.charge_kw
                        - (1 / 0.95 - 1) * g.discharge_kw
                    ).sum()
                )
                vals = [g.p_error_kw.abs().max(), g.q_error_kvar.abs().max(), abs(balance)]
                check(
                    vals[0] < 0.01 and vals[1] < 0.01 and vals[2] < 1e-5,
                    'AC residual tolerance failed',
                )
                maxima[kind] = [max(x, y) for x, y in zip(maxima[kind], vals)]
                count[kind] += len(g)
                violation[kind] += int(v.sum())
                score = (
                    0.25
                    * (
                        g.import_kw + 0.25 * g.export_kw + 0.02 * (g.charge_kw + g.discharge_kw)
                    ).sum()
                    + 3 * g.import_kw.max()
                    + g.export_kw.max()
                )
                near(score, row[kind + '_score'], 'AC score mismatch', 1e-6)
                check(
                    row['planned_status' if kind == 'planned' else 'status']
                    == ('AC_LIMIT_VIOLATIONS' if v.any() else 'AC_FEASIBLE'),
                    'AC status mismatch',
                )
                if kind == 'realised':
                    check(
                        not v.any() and row.violation_quarters == 0,
                        'Unexpected realised violations',
                    )
                    near(
                        [g.import_kw.max(), g.export_kw.max()],
                        [row.observed_peak_import_kw, row.observed_peak_export_kw],
                        'Peak mismatch',
                    )
                    profile = g[['native_load_kw', 'sgen_kw']].to_numpy()
                    if ref is None:
                        ref = profile
                    else:
                        near(
                            profile,
                            ref,
                            'Realised electrical profiles differ between methods',
                            1e-5,
                        )
    for kind in count:
        check(count[kind] == 1152, 'AC record count mismatch')
        print(
            kind,
            'AC records:',
            count[kind],
            'violation records:',
            violation[kind],
            'max P/Q/energy residuals:',
            maxima[kind],
        )
    print(
        'Mean realised score by method:', summary.groupby('method').realised_score.mean().to_dict()
    )


if __name__ == '__main__':
    state_audit()
    meta = forecast_audit()
    ac_audit(meta)
    print('EXPERIMENTS 012 AND 013 FINAL AUDIT PASSED')
