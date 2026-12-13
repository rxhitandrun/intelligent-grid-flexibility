"""Experiment 011 stage 1: deterministic operating-day selection, no AC solves.
Run from repository root: python experiment_011_select_days.py
"""

from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd
import simbench as sb
import benchmark_native_study as core

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results/experiment_011/day_selection'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def get_annual(net):
    raw = sb.get_absolute_values(net, profiles_instead_of_study_cases=True)
    times = pd.DatetimeIndex(
        pd.to_datetime(net.profiles['load']['time'], dayfirst=True, format='mixed', errors='raise')
    )
    tables = {}
    for key, f in raw.items():
        e, c = key.split('.') if isinstance(key, str) else key
        if len(f.columns) == 0:
            continue
        require(len(f) == len(times), f'Length mismatch: {key}')
        require(f.columns.isin(net[e].index).all(), f'Unknown elements: {key}')
        tables[e, c] = f.reset_index(drop=True)
    for key in [('load', 'p_mw'), ('load', 'q_mvar'), ('sgen', 'p_mw')]:
        require(key in tables, f'Missing profile: {key}')
    return times, tables


def aggregate_kw(net, table, element):
    weights = net[element].loc[table.columns, 'scaling'].astype(float) * net[element].loc[
        table.columns, 'in_service'
    ].astype(float)
    return table.to_numpy(dtype=float) @ weights.to_numpy() * 1000


def select_days(net, times, tables):
    load = aggregate_kw(net, tables['load', 'p_mw'], 'load')
    gen = aggregate_kw(net, tables['sgen', 'p_mw'], 'sgen')
    rows, rejected = [], []
    positions = pd.Series(np.arange(len(times)), index=times)
    for day, group in positions.groupby(times.normalize(), sort=True):
        pos = group.to_numpy(dtype=int)
        expected = pd.date_range(day, periods=96, freq='15min')
        if not times[pos].equals(expected):
            rejected.append(
                {
                    'date': str(day.date()),
                    'records': len(pos),
                    'reason': 'Not a regular midnight-to-midnight 96-quarter day',
                }
            )
            continue
        if not all(np.isfinite(f.iloc[pos].to_numpy(dtype=float)).all() for f in tables.values()):
            rejected.append(
                {'date': str(day.date()), 'records': len(pos), 'reason': 'Nonfinite profile values'}
            )
            continue
        p, g = load[pos], gen[pos]
        n = p - g
        season = {
            12: 'DJF',
            1: 'DJF',
            2: 'DJF',
            3: 'MAM',
            4: 'MAM',
            5: 'MAM',
            6: 'JJA',
            7: 'JJA',
            8: 'JJA',
            9: 'SON',
            10: 'SON',
            11: 'SON',
        }[day.month]
        rows.append(
            dict(
                date=day.date().isoformat(),
                season=season,
                first_row=int(pos[0]),
                last_row=int(pos[-1]),
                load_kwh=float(p.sum() / 4),
                generation_kwh=float(g.sum() / 4),
                net_energy_kwh=float(n.sum() / 4),
                peak_load_kw=float(p.max()),
                peak_generation_kw=float(g.max()),
                proxy_peak_import_kw=float(max(0, n.max())),
                proxy_peak_export_kw=float(max(0, -n.min())),
            )
        )
    daily = pd.DataFrame(rows)
    require(not daily.empty, 'No regular days found')
    selected = []

    def add(row, role):
        selected.append(dict(role=role, **row.to_dict()))

    ref = daily.loc[daily.date == '2016-02-03']
    require(len(ref) == 1, 'Experiment 009 reference date missing')
    require(int(ref.iloc[0].first_row) == 33 * 96, 'Reference row mismatch')
    add(ref.iloc[0], 'reference_009')
    for season in ('DJF', 'MAM', 'JJA', 'SON'):
        subset = daily[daily.season == season].copy()
        require(not subset.empty, f'No eligible days in {season}')
        subset['distance'] = (subset.net_energy_kwh - subset.net_energy_kwh.median()).abs()
        add(
            subset.sort_values(['distance', 'date']).iloc[0].drop(labels='distance'),
            f'{season}_median_net_energy',
        )
    add(
        daily.sort_values(['proxy_peak_import_kw', 'date'], ascending=[False, True]).iloc[0],
        'annual_max_proxy_import',
    )
    add(
        daily.sort_values(['proxy_peak_export_kw', 'date'], ascending=[False, True]).iloc[0],
        'annual_max_proxy_export',
    )
    return (
        daily,
        pd.DataFrame(selected),
        pd.DataFrame(rejected, columns=['date', 'records', 'reason']),
    )


def main():
    require(
        not OUT.exists(),
        f'Output directory already exists: {OUT}; preserve or move it before repeating.',
    )
    net = sb.get_simbench_net(core.CODE)
    times, tables = get_annual(net)
    daily, selected, rejected = select_days(net, times, tables)
    # Cross-check the calendar slicing against the previously validated day-index API.
    old, old_times = core.native_profiles(net, sb, 33)
    row = int(selected.loc[selected.role == 'reference_009', 'first_row'].iloc[0])
    require(set(old) == set(tables), 'Reference profile keys differ')
    for key, frame in old.items():
        require(
            frame.equals(tables[key].iloc[row : row + 96].reset_index(drop=True)),
            f'Reference profile mismatch: {key}',
        )
    require(
        times[row : row + 96].equals(
            pd.DatetimeIndex(pd.to_datetime(old_times, dayfirst=True, format='mixed'))
        ),
        'Reference timestamp mismatch',
    )
    ref = pd.read_csv(ROOT / 'results/experiment_009/day_033_baseline/daily_summary.csv').iloc[0]
    sr = selected.loc[selected.role == 'reference_009'].iloc[0]
    require(
        np.isclose(sr.load_kwh, ref.native_load_kwh, atol=1e-5, rtol=0),
        'Reference demand energy mismatch',
    )
    require(
        np.isclose(sr.generation_kwh, ref.sgen_kwh, atol=1e-5, rtol=0),
        'Reference generation energy mismatch',
    )
    OUT.mkdir(parents=True, exist_ok=False)
    daily.to_csv(OUT / 'eligible_days.csv', index=False)
    selected.to_csv(OUT / 'selected_days.csv', index=False)
    rejected.to_csv(OUT / 'rejected_days.csv', index=False)
    meta = dict(
        network=core.CODE,
        python=sys.version,
        simbench=sb.__version__,
        core_sha256=hashlib.sha256(Path(core.__file__).read_bytes()).hexdigest(),
        reference_commit='6451724',
        timestamp_basis='Native SimBench calendar labels; no timezone conversion or assumed DST correction',
        selection='Reference + closest to seasonal median net daily energy + annual extremes of coincident net power; ties by earliest date. Duplicate roles on the same date are retained in manifest but should be simulated only once.',
        proxy='Sum of profiled in-service load P minus profiled in-service sgen P with native scaling; no network losses or DERs. Not AC power flow.',
        exclusions='Irregular or incomplete calendar days and nonfinite profiles.',
        temperatures='For initial electrical seasonality comparison retain Experiment 009 illustrative temperature in all days; no claim of actual seasonal weather.',
        reference_regression='All profile tables and timestamps exactly match day-index 33; daily load and generation match saved AC summaries within 1e-5 kWh.',
    )
    (OUT / 'provenance.json').write_text(json.dumps(meta, indent=2))
    print('Network:', core.CODE, '| Annual rows:', len(times))
    print('First/last timestamp:', times[0], times[-1])
    print('Eligible days:', len(daily), '| Rejected days:', len(rejected))
    print('\nELIGIBLE DAYS BY SEASON\n', daily.groupby('season').size().to_string())
    print('\nREJECTED DAYS\n', rejected.to_string(index=False))
    print(
        '\nSELECTED DAY MANIFEST (loss-free proxies, NOT AC results)\n',
        selected.round(5).to_string(index=False),
    )
    print('Unique selected dates:', selected.date.nunique())
    print('Experiment 009 profile and energy regression: PASS')
    print('Outputs:', OUT)
    print('EXPERIMENT 011 DAY SELECTION COMPLETE')


if __name__ == '__main__':
    main()
