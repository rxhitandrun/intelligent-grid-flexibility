"""Experiment 010: RAPT electrical shape transfer and temperature comparison.
Run --prepare first, then --case A and --case B separately. No network downloads.
Reuses the Experiment 009 solver and the existing ingestion data gates unchanged.
"""

import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

import benchmark_native_study as core
from empirical_profile_ingest import read_house, aggregate_day

ROOT = Path(__file__).resolve().parent
DAY = '2017-02-03'
DAY_INDEX = 33
TZ = 'Europe/Zurich'
RAW = ROOT / 'data/raw/rapt/data'
PROFILE = ROOT / f'data/processed/rapt_house_e_{DAY}.csv'
TEMP_COL = 'E_weather_temperature_out'
DOI = 'https://doi.org/10.5281/zenodo.3581895'
PAPER = 'https://doi.org/10.3390/data5010017'
require = core.require


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare_profile(power_path, weather_path, out):
    """Validate a complete winter day; aggregate interval-mean W to kW."""
    q = aggregate_day(read_house(power_path), DAY)
    w = pd.read_hdf(weather_path, key='data')
    require(TEMP_COL in w.columns, 'Missing measured outdoor temperature')
    t = pd.to_numeric(w[TEMP_COL], errors='raise')
    t.index = pd.to_datetime(t.index, errors='raise')
    start = pd.Timestamp(DAY, tz=TZ)
    end = start + pd.Timedelta(days=1)
    if t.index.tz is None:
        t = t.loc[(t.index >= start.tz_localize(None)) & (t.index < end.tz_localize(None))].copy()
        t.index = t.index.tz_localize(TZ, ambiguous='raise', nonexistent='raise')
    else:
        t.index = t.index.tz_convert(TZ)
        t = t.loc[(t.index >= start) & (t.index < end)]
    expected = pd.date_range(start, periods=24, freq='h')
    require(t.index.equals(expected), 'Expected 24 consecutive hourly weather measurements')
    require(np.isfinite(t.to_numpy()).all(), 'Missing/nonfinite measured weather; no filling')
    q['temperature_c'] = t.reindex(q.index.floor('h')).to_numpy()
    require(np.isfinite(q.to_numpy()).all(), 'Nonfinite output')
    q.insert(0, 'timestamp_utc', q.index.tz_convert('UTC').strftime('%Y-%m-%dT%H:%M:%SZ'))
    out.parent.mkdir(parents=True, exist_ok=True)
    q.to_csv(out, index=False)
    meta = {
        'dataset': 'iHomeLab RAPT House E, author-preprocessed data',
        'doi': DOI,
        'paper': PAPER,
        'license': 'CC-BY (paper)',
        'source_files': {p.name: sha(p) for p in (power_path, weather_path)},
        'source_columns': ['E_total_cons_power', 'E_prod_power', TEMP_COL],
        'source_time_zone': TZ,
        'timestamp_assumption': 'Published winter UTC+1 convention; summer/DST not assessed',
        'day': DAY,
        'selection_rule': 'Minimum hourly temperature RMSE among complete positive-PV February days; selected before optimisation',
        'source_resolution_minutes': {'power': 5, 'temperature': 60},
        'source_power_units': 'W (mean)',
        'output_resolution_minutes': 15,
        'output_power_units': 'kW (mean)',
        'output_sha256': sha(out),
        'load_kwh': float(q.load_kw.sum() / 4),
        'pv_kwh': float(q.pv_kw.sum() / 4),
        'weather_source': 'RAPT House E local weather station',
        'weather_temperature_units': 'C',
        'weather_mapping': 'Hourly value held over four quarters',
        'temperature_mean_c': float(t.mean()),
        'temperature_min_c': float(t.min()),
        'temperature_max_c': float(t.max()),
        'temperature_rmse_vs_reference_c': float(
            np.sqrt(np.mean((t.to_numpy() - core.OUTDOOR) ** 2))
        ),
        'caveats': 'Original publication may interpolate short gaps. No additional gap filling. Measured shapes are transferred to a different benchmark feeder; no site validation. Added EV/HP demand is hypothetical.',
        'created_utc': datetime.now(timezone.utc).isoformat(),
    }
    out.with_suffix('.json').write_text(json.dumps(meta, indent=2))
    print(
        'Electrical records:', len(q), '| load kWh:', meta['load_kwh'], '| PV kWh:', meta['pv_kwh']
    )
    print('Temperature records:', len(t), '| mean/min/max C:', t.mean(), t.min(), t.max())
    print('Temperature RMSE vs reference C:', meta['temperature_rmse_vs_reference_c'])
    print('UTC start/end:', q.timestamp_utc.iloc[0], q.timestamp_utc.iloc[-1])
    print('CSV:', out, '| SHA-256:', meta['output_sha256'])
    print('Provenance:', out.with_suffix('.json'))
    print('EMPIRICAL PROFILE GATE PASSED')
    return q, meta


def audit_summary(sums, expected):
    """Regression check for matched electrical energy and whole-system balance."""
    require(len(sums) == 5, 'Expected five scenarios')
    for col in ('native_load_kwh', 'sgen_kwh'):
        require(
            np.allclose(sums[col], expected[col], rtol=0, atol=1e-5),
            f'{col}: reference daily energy changed',
        )
    require(
        np.allclose(sums.ev_battery_kwh, [0, 72, 72, 72, 72], rtol=0, atol=1e-5),
        'EV energy mismatch',
    )
    residual = (
        sums.import_kwh
        + sums.sgen_kwh
        - sums.export_kwh
        - sums.native_load_kwh
        - sums.ev_battery_kwh / core.EVE
        - sums.hp_kwh
        - sums.battery_loss_kwh
        - sums.loss_kwh
    )
    require(residual.abs().max() < 1e-5, 'Whole-system energy balance failure')
    require(
        sums.max_p_error_kw.max() < 0.01 and sums.max_q_error_kvar.max() < 0.01,
        'AC power balance failure',
    )
    return residual


def run(case, profile):
    import pandapower as pp
    import simbench as sb

    root = ROOT / 'results/experiment_010' / f'day_{DAY_INDEX:03d}' / DAY / f'case_{case.lower()}'
    require(
        not root.exists(),
        f'Output directory already exists: {root}. Preserve or move it before repeating.',
    )
    net = sb.get_simbench_net(core.CODE)
    tables, native_times = core.native_profiles(net, sb, DAY_INDEX)
    measured, times, prov = core.empirical_transfer(net, tables, profile)
    require(
        prov['day'] == DAY
        and pd.to_datetime(times[0], utc=True).tz_convert(TZ).date().isoformat() == DAY,
        'Unexpected empirical day',
    )
    tout = core.OUTDOOR.copy() if case == 'A' else measured
    thermal_source = (
        'Illustrative Experiment 009 temperature (unchanged)'
        if case == 'A'
        else 'Measured RAPT House E outdoor temperature'
    )
    ref = pd.read_csv(ROOT / 'results/experiment_009/day_033_baseline/daily_summary.csv').iloc[0]
    candidates = net.load[
        net.load.in_service & net.load.profile.astype(str).str.upper().str.startswith('H0')
    ]
    require(candidates.bus.nunique() >= 3, 'Fewer than three H0 buses')
    buses = (
        candidates.groupby('bus')
        .p_mw.sum()
        .sort_values(ascending=False, kind='stable')
        .head(3)
        .index.tolist()
    )
    ref_meta = json.loads((ROOT / 'results/experiment_009/day_033_der/provenance.json').read_text())
    require(buses == ref_meta['der_buses'], 'DER placement differs from Experiment 009')
    inventories = {e: net[e].copy() for e in ('load', 'sgen')}
    grid = core.Grid(net, pp, tables, buses)
    print(
        'Case:', case, '| Native reference:', native_times[0], '| Empirical date:', DAY, flush=True
    )
    print('Temperature source:', thermal_source, '| DER buses:', buses, flush=True)
    print(
        'Replaced load IDs:',
        prov['replaced_load_ids'],
        '| PV IDs:',
        prov['replaced_pv_ids'],
        flush=True,
    )
    # Verify the fixed-temperature comparator is physically feasible first.
    fixed = core.uncontrolled(tout)
    _, g = core.evaluate(grid, None, tout, 'Empirical-shape baseline')
    cases = [g]
    print('Baseline:', core.summary(g), flush=True)
    base, _ = core.evaluate(grid, None, tout, 'hourly baseline', quarter=False)
    _, gf = core.evaluate(grid, fixed, tout, 'Uncontrolled devices')
    cases.append(gf)
    schedules = {'Uncontrolled devices': fixed}
    ind, _ = core.optimise(grid, tout, fixed, base, 'independent')
    _, gi = core.evaluate(grid, ind, tout, 'Independent flexibility')
    cases.append(gi)
    schedules['Independent flexibility'] = ind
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
            print(record, flush=True)
            if best is None or key < best[0]:
                best = (key, s, r, i + 1)
            anchor = s
        cases.append(best[2])
        schedules[label] = best[1]
        print('Selected iteration:', label, best[3], flush=True)
        for record in history:
            if record['scenario'] == label:
                record['selected'] = record['iteration'] == best[3]
    result = pd.concat(cases, ignore_index=True)
    require(len(result) == 480 and all(len(r) == 96 for r in cases), 'Incomplete final AC records')
    result['timestamp'] = result.slot.map(dict(enumerate(times)))
    sums = pd.DataFrame([core.summary(r) for r in cases])
    sums['whole_system_balance_kwh'] = audit_summary(sums, ref)
    rows, device_audit = [], []
    for label, s in schedules.items():
        e, t = core.states(*s, tout)
        ev, hp, c, d = s
        device_audit.append(
            dict(
                scenario=label,
                min_soc_pct=100 * e.min() / core.BE,
                max_soc_pct=100 * e.max() / core.BE,
                final_soc_pct=100 * e[-1] / core.BE,
                min_temp_c=t.min(),
                max_temp_c=t.max(),
                final_temp_error_c=np.max(np.abs(t[:, -1] - 21)),
                max_ev_energy_error_kwh=np.max(np.abs(core.EVE * ev.sum(axis=2) - 12)),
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
    root.mkdir(parents=True, exist_ok=False)
    for name, df in inventories.items():
        df.to_csv(root / f'native_{name}_inventory.csv')
    for name, df in [
        ('quarter_hour_results', result),
        ('daily_summary', sums),
        ('violations', result[result.violation]),
        ('iteration_history', pd.DataFrame(history)),
        ('device_schedule', pd.DataFrame(rows)),
        ('device_audit', pd.DataFrame(device_audit)),
    ]:
        df.to_csv(root / f'{name}.csv', index=False)
    metadata = dict(
        experiment='010',
        case=case,
        native_day_index=DAY_INDEX,
        empirical_day=DAY,
        network=core.CODE,
        base_commit='7763405',
        core_sha256=sha(Path(core.__file__)),
        python=sys.version,
        versions={
            x: version(x) for x in ('numpy', 'pandas', 'scipy', 'pandapower', 'simbench', 'tables')
        },
        native_timestamps=native_times,
        empirical_timestamps_utc=times,
        der_buses=buses,
        battery_bus=buses[-1],
        temperature_source=thermal_source,
        outdoor_hourly_c=tout.tolist(),
        empirical_provenance=prov,
        ac_solver=dict(
            algorithm='nr',
            init='dc',
            max_iteration=30,
            calculate_voltage_angles=True,
            numba=False,
            check_connectivity=True,
        ),
        limits='0.95–1.05 pu; 100% line/transformer; same device limits as Experiment 009',
        caveats='Hourly controls evaluated on quarter-hour AC states. Shared measured shapes eliminate household/PV diversity; native daily energy matched, not site validation. Illustrative optimisation objective; no global optimality claim.',
    )
    (root / 'provenance.json').write_text(json.dumps(metadata, indent=2, default=str))
    print(sums.round(6).to_string(index=False))
    print('\nDEVICE AUDIT\n', pd.DataFrame(device_audit).round(7).to_string(index=False))
    print('Actual final AC records:', len(result), '| Outputs:', root)
    print(
        'NETWORK-AWARE:', 'AC FEASIBLE' if not cases[-1].violation.any() else 'AC VIOLATIONS REMAIN'
    )
    if not cases[-2].violation.any():
        print(
            'Unconstrained joint scheduling already AC feasible; no additional feasibility benefit established.'
        )
    print('ENERGY AND DEVICE AUDIT PASSED')
    try:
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
            ax.set(
                xlabel='Hour of day (Swiss winter time)',
                ylabel=ylabel,
                title=f'Experiment 010{case}: {DAY}',
            )
            ax.legend(fontsize=8)
            ax.grid(alpha=0.25)
            fig.tight_layout()
            fig.savefig(root / f'{col}.png', dpi=180)
            plt.close(fig)
    except ImportError as exc:
        print('Optional figures skipped:', exc)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--prepare', action='store_true')
    mode.add_argument('--case', choices=['A', 'B'])
    args = p.parse_args()
    if args.prepare:
        prepare_profile(RAW / 'dfE_300s.hdf', RAW / 'dfE_3600s.hdf', PROFILE)
    else:
        run(args.case, PROFILE)


if __name__ == '__main__':
    main()
