"""011B/C/D: stress optimisation, aggregate device scaling, export-peak sensitivity.
Run from repository root: python experiment_011_combined.py --all
No prior files changed. Resume skips successful cases with identical input hashes.
Hourly device controls; quarter-hour AC sensitivities and final AC validation.
"""

from pathlib import Path
import argparse, copy, hashlib, json, sys, traceback
from importlib.metadata import version
import numpy as np
import pandas as pd
import benchmark_native_study as core
from experiment_011_multiday import slice_day
from experiment_011_stress_screen import scale_native, classify

ROOT = Path(__file__).resolve().parent
BASE = ROOT / 'results/experiment_011'
MANIFEST = BASE / 'day_selection/selected_days.csv'
OUT = BASE / 'combined'
REF = BASE / 'multiday'
PROFILE = ROOT / 'data/processed/rapt_house_e_2017-02-03.csv'
LABELS = [
    'Native baseline',
    'Uncontrolled devices',
    'Independent flexibility',
    'Joint without network limits',
    'Network-aware coordinated',
]
require = core.require


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def plan():
    cases = []

    def add(stage, date, demand=1.0, pv=1.0, factor=1.0, weight=0.0, empirical=False):
        ident = f'{date}_d{demand:g}_p{pv:g}_f{factor:g}_w{weight:g}' + (
            '_rapt' if empirical else ''
        )
        cases.append(
            dict(
                stage=stage,
                id=ident,
                date=date,
                demand=float(demand),
                pv=float(pv),
                factor=float(factor),
                weight=float(weight),
                empirical=empirical,
            )
        )

    for level in (2.0, 2.1, 2.2, 2.3, 3.0):
        add('011B', '2016-01-01', demand=level)
        add('011B', '2016-07-27', pv=level)
    for f in (1.0, 2.0, 4.0):
        add('011C', '2016-02-03', factor=f)
        add('011C', '2016-07-27', pv=2.2, factor=f)
    for w in (0.0, 1.0, 3.0, 6.0):
        add('011D', '2016-07-27', weight=w)
        add('011D', '2016-02-03', weight=w, empirical=True)
    return cases


class AggregateGrid:
    """Representative-device schedule in original units, physical injections scaled.
    f identical EVs per cohort, thermal groups in parallel, battery modules in parallel.
    Base per-unit state checks remain valid; no globals modified.
    """

    def __init__(self, grid, factor):
        self.grid = grid
        self.factor = factor
        self.lo = grid.lo
        self.hi = grid.hi
        self.added = grid.added
        st = grid.store
        if st is not None:
            for col in ('max_e_mwh', 'min_e_mwh', 'sn_mva'):
                grid.net.storage.at[st, col] *= factor

    def solve(self, slot, x=None, storage=0.0, hourly=False):
        return self.grid.solve(
            slot,
            None if x is None else np.asarray(x) * self.factor,
            storage * self.factor,
            hourly=hourly,
        )


def objective(g, w):
    return float(core.score(g) + w * g.export_kw.max())


def evaluate(grid, s, tout, label, times, pp):
    rows = []
    f = grid.factor
    if s is not None:
        e, t = core.states(*s, tout)
        ev, hp, c, d = s
    for k in range(96):
        h = k // 4
        row = dict(scenario=label, slot=k, hour=h, timestamp=str(times[k]))
        x = np.zeros(3) if s is None else ev[:, :, h].sum(axis=1) + hp[:, h]
        bat = 0.0 if s is None else c[h] - d[h]
        try:
            _, r = grid.solve(k, x, bat)
            r.update(
                ev_kw=0.0 if s is None else f * ev[:, :, h].sum(),
                hp_kw=0.0 if s is None else f * hp[:, h].sum(),
                charge_kw=0.0 if s is None else f * c[h],
                discharge_kw=0.0 if s is None else f * d[h],
            )
            row.update(r, converged=True, error='')
        except pp.auxiliary.LoadflowNotConverged as exc:
            row.update(converged=False, error=str(exc))
        rows.append(row)
    g = pd.DataFrame(rows)
    for col in (
        'min_vm_pu',
        'max_vm_pu',
        'max_line_pct',
        'max_trafo_pct',
        'import_kw',
        'export_kw',
        'violation',
    ):
        if col not in g:
            g[col] = np.nan
    return g


def optimise(grid, tout, anchor, base, mode, weight, trust=20.0):
    """Same device equations as 009; joint objective and limits at all 96 quarters.
    Independent comparator uses original hourly proxy; peak export penalty applies
    to all modes, independently for each independent device category.
    """
    f = grid.factor
    lp = core.LP()
    ev = lp.block((3, 2, 24), 0, 7)
    hp = lp.block((3, 24), 0, core.HP)
    t = lp.block((3, 25), 20, 22)
    c = lp.block((24,), 0, core.BP)
    d = lp.block((24,), 0, core.BP)
    e = lp.block((25,), 0.2 * core.BE, 0.9 * core.BE)
    independent = mode == 'independent'
    count = 3 if independent else 1
    n = 24 if independent else 96
    imp = lp.block((count, n))
    exp = lp.block((count, n))
    peak = lp.block((count,))
    export_peak = lp.block((count,))
    slack = lp.block((1,), 0, None if mode == 'network' else 0)[0]
    cop = np.clip(2.5 + 0.08 * (tout - 2), 2, 4)
    for b in range(3):
        for j, (a, z) in enumerate(core.WINDOWS):
            r = lp.row()
            r[ev[b, j]] = core.EVE
            lp.equal(r, 12.0)
            for h in range(24):
                if not a <= h < z:
                    lp.fix(ev[b, j, h])
        lp.fix(t[b, 0], 21.0)
        lp.fix(t[b, -1], 21.0)
        for h in range(24):
            r = lp.row()
            r[t[b, h + 1]] = 1
            r[t[b, h]] = -core.A
            r[hp[b, h]] = -(1 - core.A) * cop[h] / core.UA
            lp.equal(r, (1 - core.A) * tout[h])
    lp.fix(e[0], 0.2 * core.BE)
    lp.fix(e[-1], 0.2 * core.BE)
    for h in range(24):
        if h not in [11, 12, 13]:
            lp.fix(c[h])
        if h not in [18, 19, 20]:
            lp.fix(d[h])
        r = lp.row()
        r[e[h + 1]] = 1
        r[e[h]] = -1
        r[c[h]] = -core.ETA
        r[d[h]] = 1 / core.ETA
        lp.equal(r, 0.0)

        def account(parts, offsets, k):
            for j, (r, off) in enumerate(zip(parts, offsets)):
                r = r.copy()
                r[imp[j, k]] = -1
                r[exp[j, k]] = 1
                lp.equal(r, -off)
                r = lp.row()
                r[imp[j, k]] = 1
                r[peak[j]] = -1
                lp.upper(r, 0.0)
                r = lp.row()
                r[exp[j, k]] = 1
                r[export_peak[j]] = -1
                lp.upper(r, 0.0)

        if independent:
            parts = [lp.row() for _ in range(3)]
            parts[0][ev[:, :, h].ravel()] = f
            parts[1][hp[:, h]] = f
            parts[2][c[h]] = f
            parts[2][d[h]] = -f
            account(parts, [base[h, -1]] * 3, h)
            continue
        x = core.netpower(anchor)[:, h]
        ae, ah, ac, ad = anchor
        load = ae[:, :, h].sum(axis=1) + ah[:, h]
        bat = ac[h] - ad[h]
        rows = []
        for b in range(3):
            r = lp.row()
            r[ev[b, :, h]] = 1
            r[hp[b, h]] = 1
            if b == 2:
                r[c[h]] = 1
                r[d[h]] = -1
            rows.append(r)
            lp.upper(r, x[b] + trust)
            lp.upper(-r, -x[b] + trust)
        for k in range(4 * h, 4 * h + 4):
            y, _ = grid.solve(k, load, bat)
            J = []
            # One physical kW perturbation even at higher device penetration.
            for b in range(3):
                v = load.copy()
                v[b] += 1 / f
                yp, _ = grid.solve(k, v, bat)
                J.append((yp - y) * f)
            J = np.array(J).T
            offset = y - J @ x
            coeff = J @ np.array(rows)
            account([coeff[-1]], [offset[-1]], k)
            if mode == 'network':
                for j in range(len(y) - 1):
                    if np.isfinite(grid.hi[j]):
                        r = coeff[j].copy()
                        r[slack] = -1
                        lp.upper(r, grid.hi[j] - 0.05 - offset[j])
                    if np.isfinite(grid.lo[j]):
                        r = -coeff[j].copy()
                        r[slack] = -1
                        lp.upper(r, offset[j] - grid.lo[j] - 0.05)
    dt = 1.0 if independent else 0.25
    cost = lp.row()
    cost[imp] = dt
    cost[exp] = 0.25 * dt
    cost[peak] = 3.0
    cost[export_peak] = weight
    cost[c] = 0.02 * f
    cost[d] = 0.02 * f
    if mode == 'network':
        first = lp.row()
        first[slack] = 1
        res = lp.run(first)
        lp.bounds[slack] = (0, max(0, res.x[slack]) + 1e-7)
    res = lp.run(cost)
    x = res.x
    s = tuple(np.maximum(x[i], 0) for i in (ev, hp, c, d))
    ee, tt = core.states(*s, tout)
    require(
        np.allclose(ee, x[e], atol=core.EPS, rtol=0)
        and np.allclose(tt, x[t], atol=core.EPS, rtol=0),
        'LP state verification',
    )
    return s, float(res.x[slack])


def summarise(g, w, expected, f):
    s = classify(g)
    if s['converged_quarters'] == 96:
        require(
            abs(s['native_load_kwh'] - expected[0]) < 1e-5
            and abs(s['sgen_kwh'] - expected[1]) < 1e-5,
            'Native energy changed',
        )
        target = 0 if g.scenario.iloc[0] == LABELS[0] else 72 * f
        require(abs(s['ev_battery_kwh'] - target) < 1e-5, 'EV delivery mismatch')
        s.update(ac_score=core.score(g), weighted_ac_score=objective(g, w))
    return dict(scenario=g.scenario.iloc[0], **{k: v for k, v in s.items() if k != 'scenario'})


def select_key(g, w, mode):
    failed = 96 - int(g.converged.sum())
    if failed:
        return (
            (1, failed, float('inf'), float('inf'))
            if mode == 'network'
            else (1, failed, float('inf'))
        )
    if mode == 'network':
        return (0, int(g.violation.any()), float(g.severity_pct_points.max()), objective(g, w))
    return (0, 0, objective(g, w))


def audit_schedule(s, tout, f, label, buses):
    e, t = core.states(*s, tout)
    ev, hp, c, d = s
    audit = dict(
        scenario=label,
        ev_battery_kwh=float(f * core.EVE * ev.sum()),
        max_per_ev_energy_error_kwh=float(np.abs(core.EVE * ev.sum(axis=2) - 12).max()),
        min_soc_pct=100 * e.min() / core.BE,
        max_soc_pct=100 * e.max() / core.BE,
        final_soc_pct=100 * e[-1] / core.BE,
        min_temp_c=t.min(),
        max_temp_c=t.max(),
        final_temp_error_c=np.abs(t[:, -1] - 21).max(),
    )
    rows = []
    for h in range(24):
        for b, bus in enumerate(buses):
            rows.append(
                dict(
                    scenario=label,
                    hour=h,
                    bus=bus,
                    ev_day_kw=f * ev[b, 0, h],
                    ev_evening_kw=f * ev[b, 1, h],
                    hp_kw=f * hp[b, h],
                    temp_start_c=t[b, h],
                    temp_end_c=t[b, h + 1],
                    outdoor_c=tout[h],
                    battery_charge_kw=f * c[h] if b == 2 else 0,
                    battery_discharge_kw=f * d[h] if b == 2 else 0,
                    battery_start_kwh=f * e[h] if b == 2 else np.nan,
                    battery_end_kwh=f * e[h + 1] if b == 2 else np.nan,
                )
            )
    return audit, rows


def regression(g, ref, label):
    ref = ref.set_index('scenario').loc[label]
    cols = [
        'peak_import_kw',
        'peak_export_kw',
        'min_vm_pu',
        'max_vm_pu',
        'max_line_pct',
        'max_trafo_pct',
        'import_kwh',
        'export_kwh',
        'loss_kwh',
        'native_load_kwh',
        'sgen_kwh',
    ]
    require(all(k in g for k in cols), 'Incomplete regression case')
    error = max(abs(float(g[k]) - float(ref[k])) for k in cols)
    require(error < 1e-5, f'Baseline/uncontrolled regression failed {label}: {error}')
    return error


def run_case(spec, base_net, times, annual, manifest, buses, pp, hashes, folder):
    row = manifest[manifest.date == spec['date']].iloc[0]
    ts, tables = slice_day(times, annual, row)
    net = copy.deepcopy(base_net)
    tout = core.OUTDOOR.copy()
    f = spec['factor']
    w = spec['weight']
    if spec['empirical']:
        tout, ts, prov = core.empirical_transfer(net, tables, PROFILE)
    scale_native(net, spec['demand'], spec['pv'])
    expected = (row.load_kwh * spec['demand'], row.generation_kwh * spec['pv'])
    grid = AggregateGrid(core.Grid(net, pp, tables, buses), f)
    fixed = core.uncontrolled(tout)
    cases = []
    summaries = []
    history = []
    schedules = {}
    errors = []

    def add(g, s=None):
        cases.append(g)
        summaries.append(summarise(g, w, expected, f))
        if s is not None:
            schedules[g.scenario.iloc[0]] = s

    add(evaluate(grid, None, tout, LABELS[0], ts, pp))
    add(evaluate(grid, fixed, tout, LABELS[1], ts, pp), fixed)
    # Regression for unscaled native/empirical baseline and uncontrolled, plus screen matches when available.
    reg = {}
    if spec['demand'] == spec['pv'] == f == 1:
        ref = pd.read_csv(
            ROOT / 'results/experiment_010/day_033/2017-02-03/case_b/daily_summary.csv'
            if spec['empirical']
            else REF / spec['date'] / 'daily_summary.csv'
        )
        for i in range(2):
            label = 'Empirical-shape baseline' if spec['empirical'] and i == 0 else LABELS[i]
            reg[label] = regression(summaries[i], ref, label)
    elif f == 1 and not spec['empirical']:
        ref = pd.read_csv(BASE / 'stress_screen/screen_summary.csv')
        ref = ref[
            (ref.date == spec['date'])
            & np.isclose(ref.demand_multiplier, spec['demand'])
            & np.isclose(ref.pv_multiplier, spec['pv'])
        ]
        if len(ref) == 2:
            for i in range(2):
                reg[LABELS[i]] = regression(summaries[i], ref, LABELS[i])
    if reg:
        print('Baseline/uncontrolled regression:', reg, flush=True)
    try:
        base = np.array([grid.solve(h, np.zeros(3), 0.0, hourly=True)[0] for h in range(24)])
        ind, _ = optimise(grid, tout, fixed, base, 'independent', w)
        add(evaluate(grid, ind, tout, LABELS[2], ts, pp), ind)
    except (RuntimeError, pp.auxiliary.LoadflowNotConverged) as exc:
        errors.append(dict(scenario=LABELS[2], error=str(exc)))
        ind = fixed
        base = None
    for mode, label in [('joint', LABELS[3]), ('network', LABELS[4])]:
        anchor = ind
        best = None
        for i in range(3):
            try:
                s, slack = optimise(grid, tout, anchor, base, mode, w, trust=20 if i < 2 else 10)
                g = evaluate(grid, s, tout, label, ts, pp)
                key = select_key(g, w, mode)
                record = dict(
                    scenario=label,
                    iteration=i + 1,
                    lp_slack_pct_points=slack,
                    converged_quarters=int(g.converged.sum()),
                    quarter_violations=int(g.loc[g.converged, 'violation'].sum()),
                    weighted_ac_score=objective(g, w) if g.converged.all() else np.nan,
                )
                history.append(record)
                print(record, flush=True)
                if best is None or key < best[0]:
                    best = (key, s, g, i + 1)
                if not g.converged.all():
                    break
                anchor = s
            except (RuntimeError, pp.auxiliary.LoadflowNotConverged) as exc:
                errors.append(dict(scenario=label, iteration=i + 1, error=str(exc)))
                break
        if best is not None:
            add(best[2], best[1])
            for record in history:
                if record['scenario'] == label:
                    record['selected'] = record['iteration'] == best[3]
        else:
            errors.append(dict(scenario=label, error='No candidate AC schedule produced'))
    result = pd.concat(cases, ignore_index=True)
    sums = pd.DataFrame(summaries)
    audits = []
    sched = []
    for label, s in schedules.items():
        audit, rows = audit_schedule(s, tout, f, label, buses)
        audits.append(audit)
        sched.extend(rows)
    folder.mkdir(parents=True, exist_ok=False)
    for name, df in [
        ('quarter_hour_results', result),
        ('daily_summary', sums),
        ('iteration_history', pd.DataFrame(history)),
        ('device_audit', pd.DataFrame(audits)),
        ('device_schedule', pd.DataFrame(sched)),
        ('errors', pd.DataFrame(errors, columns=['scenario', 'iteration', 'error'])),
    ]:
        df.to_csv(folder / f'{name}.csv', index=False)
    meta = dict(
        spec=spec,
        input_hashes=hashes,
        regression=reg,
        attempted_final_records=len(result),
        converged_final_records=int(result.converged.sum()),
        status='COMPLETE' if len(sums) == 5 and not errors else 'PARTIAL',
        device_factor=f,
        ev_count=int(6 * f),
        battery_kw=core.BP * f,
        battery_kwh=core.BE * f,
        heat_pump_kw=3 * core.HP * f,
        der_buses=buses,
        temperature=tout.tolist(),
        python=sys.version,
        versions={p: version(p) for p in ('numpy', 'pandas', 'scipy', 'pandapower', 'simbench')},
        method='Hourly device schedules; independent hourly proxy; joint and network quarter-hour AC sensitivities, 3 iterations. Network minimises maximum linearised limit slack before energy/peak objective. Not global infeasibility proof. Device scaling assumes identical parallel units and fixed siting. No PV curtailment. Independent comparator optimises categories separately; not a central optimum.',
    )
    (folder / 'provenance.json').write_text(json.dumps(meta, indent=2, default=str))
    cols = [
        'scenario',
        'status',
        'converged_quarters',
        'violation_quarters',
        'observed_peak_import_kw',
        'observed_peak_export_kw',
        'observed_max_trafo_pct',
        'weighted_ac_score',
    ]
    print(sums.reindex(columns=cols).round(5).to_string(index=False), flush=True)
    print('CASE', meta['status'], '| final records', len(result), '|', folder, flush=True)
    return meta


def consolidate(cases, verbose=False):
    records = []
    for spec in cases:
        folder = OUT / spec['stage'] / spec['id']
        p = folder / 'daily_summary.csv'
        if not p.exists() or not (folder / 'provenance.json').exists():
            continue
        m = json.loads((folder / 'provenance.json').read_text())
        s = pd.read_csv(p)
        for label in LABELS:
            r = s[s.scenario == label]
            records.append(
                dict(
                    **spec,
                    case_status=m['status'],
                    **(
                        r.iloc[0].to_dict()
                        if len(r)
                        else dict(scenario=label, status='NO_CANDIDATE')
                    ),
                )
            )
    if not records:
        return
    allrows = pd.DataFrame(records)
    allrows.to_csv(OUT / 'combined_summary.csv', index=False)
    for stage in ('011B', '011C', '011D'):
        d = allrows[allrows.stage == stage]
        d.to_csv(OUT / f'{stage}_summary.csv', index=False)
        cols = [
            'date',
            'demand',
            'pv',
            'factor',
            'weight',
            'empirical',
            'scenario',
            'status',
            'violation_quarters',
            'observed_peak_import_kw',
            'observed_peak_export_kw',
            'observed_max_trafo_pct',
        ]
        if verbose:
            print(
                '\n' + stage + ' SUMMARY\n',
                d.reindex(columns=cols).round(4).to_string(index=False),
                flush=True,
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--all', action='store_true')
    p.add_argument('--stage', choices=['011B', '011C', '011D'])
    p.add_argument('--plan', action='store_true')
    a = p.parse_args()
    cases = plan()
    if a.plan:
        print(pd.DataFrame(cases).to_string(index=False))
        return
    require(a.all or a.stage, 'Use --all or --stage')
    import pandapower as pp
    import simbench as sb
    from experiment_011_select_days import get_annual

    hashes = {
        str(x.relative_to(ROOT)): sha(x)
        for x in (
            Path(__file__).resolve(),
            Path(core.__file__).resolve(),
            ROOT / 'experiment_011_multiday.py',
            ROOT / 'experiment_011_select_days.py',
            ROOT / 'experiment_011_stress_screen.py',
            MANIFEST,
            BASE / 'stress_screen/screen_summary.csv',
            PROFILE,
            PROFILE.with_suffix('.json'),
        )
    }
    for path in [
        REF / d / 'daily_summary.csv' for d in ('2016-02-03', '2016-01-01', '2016-07-27')
    ] + [
        ROOT / 'results/experiment_010/day_033/2017-02-03/case_b/daily_summary.csv',
        ROOT / 'results/experiment_009/day_033_der/provenance.json',
    ]:
        hashes[str(path.relative_to(ROOT))] = sha(path)
    manifest = pd.read_csv(MANIFEST, dtype={'date': str})
    net = sb.get_simbench_net(core.CODE)
    times, annual = get_annual(net)
    buses = json.loads((ROOT / 'results/experiment_009/day_033_der/provenance.json').read_text())[
        'der_buses'
    ]
    OUT.mkdir(parents=True, exist_ok=True)
    failures = []
    for spec in cases:
        if a.stage and spec['stage'] != a.stage:
            continue
        folder = OUT / spec['stage'] / spec['id']
        print('\nSTART', spec, flush=True)
        try:
            if folder.exists():
                meta = json.loads((folder / 'provenance.json').read_text())
                require(
                    meta['input_hashes'] == hashes and meta['spec'] == spec,
                    'Existing case provenance mismatch; preserve/move before retrying',
                )
                require(
                    len(pd.read_csv(folder / 'quarter_hour_results.csv'))
                    == meta['attempted_final_records'],
                    'Existing case incomplete on disk',
                )
                print('Retaining existing case:', meta['status'], flush=True)
            else:
                meta = run_case(spec, net, times, annual, manifest, buses, pp, hashes, folder)
            if meta['status'] != 'COMPLETE':
                failures.append(dict(**spec, error='Partial optimisation; inspect case errors.csv'))
        except Exception as exc:
            failures.append(dict(**spec, error=f'{type(exc).__name__}: {exc}'))
            traceback.print_exc()
        consolidate(cases)
    consolidate(cases, verbose=True)
    pd.DataFrame(failures, columns=list(cases[0]) + ['error']).to_csv(
        OUT / 'failures.csv', index=False
    )
    print(
        'COMBINED STUDY FINISHED | Cases with software/optimisation failures:',
        len(failures),
        '| Outputs:',
        OUT,
        flush=True,
    )
    if failures:
        raise SystemExit(
            'Some cases are partial or failed; inspect failures.csv. Limit violations alone are valid results.'
        )


if __name__ == '__main__':
    main()
