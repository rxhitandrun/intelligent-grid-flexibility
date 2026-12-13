"""Experiment 011A: independent 24-hour native-profile studies.
Run --date 2016-02-03 first, then --all after reviewing the regression.
No downloads, no changes to previous experiments, no mock AC results.
"""

from pathlib import Path
import argparse
import hashlib
import json
import sys
from importlib.metadata import version
import numpy as np
import pandas as pd
import benchmark_native_study as core
from experiment_010_study import audit_summary

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results/experiment_011'
MANIFEST = OUT / 'day_selection/selected_days.csv'
REF = ROOT / 'results/experiment_009/day_033_der'
REF_DATE = '2016-02-03'
require = core.require


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def slice_day(times, annual, row):
    start, end = int(row.first_row), int(row.last_row)
    require(start >= 0 and end == start + 95, 'Invalid manifest row range')
    ts = times[start : end + 1]
    require(
        ts.equals(pd.date_range(row.date, periods=96, freq='15min')), 'Manifest calendar mismatch'
    )
    tables = {
        key: f.iloc[start : end + 1].reset_index(drop=True).copy() for key, f in annual.items()
    }
    require(
        all(len(f) == 96 and np.isfinite(f.to_numpy(float)).all() for f in tables.values()),
        'Incomplete or nonfinite daily profiles',
    )
    return ts, tables


def regression(sums):
    ref = pd.read_csv(REF / 'daily_summary.csv').set_index('scenario')
    new = sums.set_index('scenario').loc[ref.index]
    require(set(new.index) == set(ref.index), 'Reference scenario mismatch')
    cols = ref.select_dtypes(include='number').columns
    require(set(cols) <= set(new.columns), 'Reference summary columns missing')
    error = (new[cols] - ref[cols]).abs().max()
    require(
        np.allclose(new[cols], ref[cols], rtol=0, atol=1e-5),
        f'Reference regression failure:\n{error.to_string()}',
    )
    return float(error.max())


def run_day(row, roles):
    import pandapower as pp
    import simbench as sb
    from experiment_011_select_days import get_annual, aggregate_kw

    date = str(row.date)
    folder = OUT / 'multiday' / date
    require(not folder.exists(), f'Output exists: {folder}; preserve or move before repeating')
    net = sb.get_simbench_net(core.CODE)
    times, annual = get_annual(net)
    ts, tables = slice_day(times, annual, row)
    for el, col, target in [('load', 'p_mw', row.load_kwh), ('sgen', 'p_mw', row.generation_kwh)]:
        actual = aggregate_kw(net, tables[el, col], el).sum() / 4
        require(np.isclose(actual, target, rtol=0, atol=1e-5), f'{el} manifest energy mismatch')
    candidates = net.load[
        net.load.in_service & net.load.profile.astype(str).str.upper().str.startswith('H0')
    ]
    buses = (
        candidates.groupby('bus')
        .p_mw.sum()
        .sort_values(ascending=False, kind='stable')
        .head(3)
        .index.tolist()
    )
    require(
        buses == json.loads((REF / 'provenance.json').read_text())['der_buses'],
        'DER placement differs from 009',
    )
    tout = core.OUTDOOR.copy()
    grid = core.Grid(net, pp, tables, buses)
    fixed = core.uncontrolled(tout)
    _, baseline = core.evaluate(grid, None, tout, 'Native baseline')
    base, _ = core.evaluate(grid, None, tout, 'hourly baseline', quarter=False)
    _, gf = core.evaluate(grid, fixed, tout, 'Uncontrolled devices')
    ind, _ = core.optimise(grid, tout, fixed, base, 'independent')
    _, gi = core.evaluate(grid, ind, tout, 'Independent flexibility')
    cases = [baseline, gf, gi]
    schedules = {'Uncontrolled devices': fixed, 'Independent flexibility': ind}
    history = []
    for mode, label in [
        ('joint', 'Joint without network limits'),
        ('network', 'Network-aware coordinated'),
    ]:
        anchor, best = ind, None
        for i in range(3):
            s, slack = core.optimise(grid, tout, anchor, base, mode, trust=20 if i < 2 else 10)
            _, r = core.evaluate(grid, s, tout, label)
            key = (
                (core.score(r),)
                if mode == 'joint'
                else (int(r.violation.any()), r.severity_pct_points.max(), core.score(r))
            )
            record = dict(
                scenario=label,
                iteration=i + 1,
                lp_slack_pct_points=slack,
                quarter_violations=int(r.violation.sum()),
                score=core.score(r),
            )
            history.append(record)
            print(date, record, flush=True)
            if best is None or key < best[0]:
                best = (key, s, r, i + 1)
            anchor = s
        cases.append(best[2])
        schedules[label] = best[1]
        for record in history:
            if record['scenario'] == label:
                record['selected'] = record['iteration'] == best[3]
    result = pd.concat(cases, ignore_index=True)
    require(len(result) == 480 and all(len(r) == 96 for r in cases), 'Incomplete final AC records')
    result['timestamp'] = result.slot.map(dict(enumerate(ts.astype(str))))
    sums = pd.DataFrame([core.summary(r) for r in cases])
    sums['whole_system_balance_kwh'] = audit_summary(
        sums, {'native_load_kwh': row.load_kwh, 'sgen_kwh': row.generation_kwh}
    )
    sums['ac_score'] = [core.score(r) for r in cases]
    reg = regression(sums) if date == REF_DATE else None
    rows = []
    audits = []
    for label, s in schedules.items():
        e, t = core.states(*s, tout)
        ev, hp, c, d = s
        audits.append(
            dict(
                scenario=label,
                min_soc_pct=100 * e.min() / core.BE,
                max_soc_pct=100 * e.max() / core.BE,
                final_soc_pct=100 * e[-1] / core.BE,
                min_temp_c=t.min(),
                max_temp_c=t.max(),
                final_temp_error_c=np.abs(t[:, -1] - 21).max(),
                max_ev_energy_error_kwh=np.abs(core.EVE * ev.sum(axis=2) - 12).max(),
            )
        )
        for h in range(24):
            for b, bus in enumerate(buses):
                rows.append(
                    dict(
                        scenario=label,
                        hour=h,
                        bus=bus,
                        ev_day_kw=ev[b, 0, h],
                        ev_evening_kw=ev[b, 1, h],
                        hp_kw=hp[b, h],
                        temp_start_c=t[b, h],
                        temp_end_c=t[b, h + 1],
                        outdoor_c=tout[h],
                        battery_charge_kw=c[h] if b == 2 else 0,
                        battery_discharge_kw=d[h] if b == 2 else 0,
                        battery_start_kwh=e[h] if b == 2 else np.nan,
                        battery_end_kwh=e[h + 1] if b == 2 else np.nan,
                    )
                )
    folder.mkdir(parents=True, exist_ok=False)
    for name, df in [
        ('daily_summary', sums),
        ('quarter_hour_results', result),
        ('violations', result[result.violation]),
        ('iteration_history', pd.DataFrame(history)),
        ('device_schedule', pd.DataFrame(rows)),
        ('device_audit', pd.DataFrame(audits)),
    ]:
        df.to_csv(folder / f'{name}.csv', index=False)
    meta = dict(
        experiment='011A',
        date=date,
        roles=roles,
        first_row=int(row.first_row),
        last_row=int(row.last_row),
        network=core.CODE,
        base_commit='6451724',
        core_sha256=sha(Path(core.__file__)),
        manifest_sha256=sha(MANIFEST),
        python=sys.version,
        versions={x: version(x) for x in ('numpy', 'pandas', 'scipy', 'pandapower', 'simbench')},
        der_buses=buses,
        outdoor_hourly_c=tout.tolist(),
        temperature_source='Same illustrative temperature as Experiment 009, not seasonal measured weather',
        reference_max_absolute_summary_difference=reg,
        ac_solver=dict(
            algorithm='nr',
            init='dc',
            max_iteration=30,
            calculate_voltage_angles=True,
            numba=False,
            check_connectivity=True,
        ),
        limitations='Independent representative days, not a continuous simulation. All device initial/terminal states reset by design. Native profile seasonality only. Fixed DER capacities and objective. No global optimum claim.',
    )
    (folder / 'provenance.json').write_text(json.dumps(meta, indent=2, default=str))
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    for col, ylabel in [
        ('grid_kw', 'Grid import (+) / export (-), kW'),
        ('min_vm_pu', 'Minimum bus voltage, pu'),
    ]:
        fig, ax = plt.subplots(figsize=(10, 5))
        for r in cases:
            ax.plot(r.slot / 4, r[col], label=r.scenario.iloc[0])
        ax.set(xlabel='Native calendar hour', ylabel=ylabel, title=f'Experiment 011A: {date}')
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)
        fig.tight_layout()
        fig.savefig(folder / f'{col}.png', dpi=160)
        plt.close(fig)
    print('\n', date, '|', ', '.join(roles), '\n', sums.round(6).to_string(index=False), flush=True)
    print(
        'Actual final AC records:',
        len(result),
        '| Max P/Q residual:',
        sums.max_p_error_kw.max(),
        sums.max_q_error_kvar.max(),
        '| Max energy residual:',
        sums.whole_system_balance_kwh.abs().max(),
        flush=True,
    )
    print(
        'NETWORK-AWARE:',
        'AC FEASIBLE' if not cases[-1].violation.any() else 'AC VIOLATIONS REMAIN',
        flush=True,
    )
    if reg is not None:
        print(
            'EXPERIMENT 009 NUMERICAL REGRESSION PASSED; max absolute summary difference:',
            reg,
            flush=True,
        )
    print('ENERGY AND DEVICE AUDIT PASSED | Outputs:', folder, flush=True)
    return sums


def consolidate(manifest):
    rows = []
    for date, group in manifest.groupby('date', sort=False):
        path = OUT / 'multiday' / date / 'daily_summary.csv'
        if not path.is_file():
            continue
        df = pd.read_csv(path).set_index('scenario')
        b = df.loc['Uncontrolled devices']
        i = df.loc['Independent flexibility']
        j = df.loc['Joint without network limits']
        n = df.loc['Network-aware coordinated']
        rows.append(
            dict(
                date=date,
                roles=';'.join(group.role),
                uncontrolled_peak_kw=b.peak_import_kw,
                independent_peak_kw=i.peak_import_kw,
                coordinated_peak_kw=n.peak_import_kw,
                peak_reduction_pct=100 * (b.peak_import_kw - n.peak_import_kw) / b.peak_import_kw,
                uncontrolled_export_kwh=b.export_kwh,
                coordinated_export_kwh=n.export_kwh,
                independent_peak_export_kw=i.peak_export_kw,
                coordinated_peak_export_kw=n.peak_export_kw,
                uncontrolled_violations=int(b.violation_quarters),
                joint_violations=int(j.violation_quarters),
                network_violations=int(n.violation_quarters),
                joint_score=j.ac_score,
                network_score=n.ac_score,
            )
        )
    if rows:
        summary = pd.DataFrame(rows)
        summary.to_csv(OUT / 'multiday_summary.csv', index=False)
        print('\nMULTIDAY SUMMARY (completed days only)\n', summary.round(4).to_string(index=False))
        print('Completed dates:', len(summary), '/', manifest.date.nunique())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--date')
    mode.add_argument('--all', action='store_true')
    args = p.parse_args()
    manifest = pd.read_csv(MANIFEST, dtype={'date': str})
    meta = json.loads((MANIFEST.parent / 'provenance.json').read_text())
    require(meta['core_sha256'] == sha(Path(core.__file__)), 'Core script changed since selection')
    if args.date:
        require(args.date in set(manifest.date), 'Date not in selected manifest')
    if args.all or args.date != REF_DATE:
        refmeta = OUT / 'multiday' / REF_DATE / 'provenance.json'
        require(
            refmeta.is_file()
            and json.loads(refmeta.read_text()).get('reference_max_absolute_summary_difference')
            is not None,
            'Run reference regression first',
        )
    failures = []
    for date, group in manifest.groupby('date', sort=False):
        if args.date and args.date != date:
            continue
        folder = OUT / 'multiday' / date
        if args.all and folder.exists():
            # Reuse only completed outputs with matching input hashes.
            m = json.loads((folder / 'provenance.json').read_text())
            require(
                m['core_sha256'] == sha(Path(core.__file__))
                and m['manifest_sha256'] == sha(MANIFEST),
                'Existing case provenance mismatch',
            )
            require(
                len(pd.read_csv(folder / 'quarter_hour_results.csv')) == 480,
                'Incomplete existing results',
            )
            print('Skipping existing completed date:', date)
            continue
        print('\nSTART', date, flush=True)
        try:
            run_day(group.iloc[0], group.role.tolist())
        except Exception as exc:
            failures.append(dict(date=date, error_type=type(exc).__name__, message=str(exc)))
            print('CASE FAILED:', date, type(exc).__name__, str(exc), flush=True)
            if not args.all:
                raise
    if failures:
        pd.DataFrame(failures).to_csv(OUT / 'multiday_failures.csv', index=False)
    consolidate(manifest)
    if failures:
        raise SystemExit(
            'Some dates failed; inspect multiday_failures.csv. Do not claim full completion.'
        )


if __name__ == '__main__':
    main()
