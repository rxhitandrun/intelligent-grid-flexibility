"""Experiment 011B stage 1: deterministic AC stress screen (no optimisation).
Run from repository root. Requires completed 011A and its day manifest.
Tests demand growth on annual max-import day and PV growth on max-export day.
Does not alter earlier experiments. Non-convergence is not a limit violation.
"""

from pathlib import Path
import argparse
import copy
import hashlib
import json
import sys
from importlib.metadata import version
import numpy as np
import pandas as pd
import benchmark_native_study as core
from experiment_011_multiday import slice_day

ROOT = Path(__file__).resolve().parent
BASE = ROOT / 'results/experiment_011'
MANIFEST = BASE / 'day_selection/selected_days.csv'
OUT = BASE / 'stress_screen'
LEVELS = (1.0, 1.5, 2.0, 3.0, 4.0)
ROLES = ('annual_max_proxy_import', 'annual_max_proxy_export')
LABELS = ('Native baseline', 'Uncontrolled devices')
require = core.require


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def scale_native(net, demand, pv):
    """Scale native P and Q through element scaling; increase PV nameplate too."""
    require(demand > 0 and pv > 0, 'Multipliers must be positive')
    loads = net.load.index[net.load.in_service]
    gens = net.sgen.index[net.sgen.in_service]
    mask = net.sgen.profile.astype(str).str.upper().str.startswith('PV')
    if 'type' in net.sgen:
        mask |= net.sgen.type.astype(str).str.lower().isin(['pv', 'solar', 'photovoltaic'])
    pv_ids = net.sgen.index[net.sgen.in_service & mask]
    require(
        len(pv_ids) > 0 and set(pv_ids) == set(gens),
        'Expected only active PV sgens on this benchmark; inspect inventory',
    )
    net.load.loc[loads, 'scaling'] *= demand
    net.sgen.loc[pv_ids, 'scaling'] *= pv
    if 'sn_mva' in net.sgen:
        net.sgen.loc[pv_ids, 'sn_mva'] *= pv
    return pv_ids.tolist()


def classify(g):
    require(len(g) == 96 and g.slot.nunique() == 96, 'Expected all 96 attempted slots')
    good = g[g.converged].copy()
    failed = 96 - len(good)
    # Counts are for converged quarters only; never count failures as safe.
    v = good.min_vm_pu.lt(core.VMIN - 1e-8) | good.max_vm_pu.gt(core.VMAX + 1e-8)
    line = good.max_line_pct.gt(core.LMAX + 1e-6)
    trafo = good.max_trafo_pct.gt(core.LMAX + 1e-6)
    require((v | line | trafo).equals(good.violation.astype(bool)), 'Limit flag mismatch')
    violations = int(good.violation.sum())
    status = (
        'AC_NONCONVERGENCE' if failed else ('AC_LIMIT_VIOLATIONS' if violations else 'AC_FEASIBLE')
    )
    out = dict(
        attempted_quarters=96,
        converged_quarters=len(good),
        nonconverged_quarters=failed,
        violation_quarters=violations,
        voltage_violation_quarters=int(v.sum()),
        line_violation_quarters=int(line.sum()),
        trafo_violation_quarters=int(trafo.sum()),
        observed_min_vm_pu=good.min_vm_pu.min(),
        observed_max_vm_pu=good.max_vm_pu.max(),
        observed_max_line_pct=good.max_line_pct.max(),
        observed_max_trafo_pct=good.max_trafo_pct.max(),
        observed_peak_import_kw=good.import_kw.max(),
        observed_peak_export_kw=good.export_kw.max(),
        status=status,
    )
    if not failed:
        sums = core.summary(good)
        residual = (
            sums['import_kwh']
            + sums['sgen_kwh']
            - sums['export_kwh']
            - sums['native_load_kwh']
            - sums['ev_battery_kwh'] / core.EVE
            - sums['hp_kwh']
            - sums['battery_loss_kwh']
            - sums['loss_kwh']
        )
        require(abs(residual) < 1e-5, f'Whole-system energy balance failure {residual}')
        out.update(sums, whole_system_balance_kwh=residual)
    return out


def screen_case(net, tables, timestamps, buses, pp, demand, pv):
    scale_native(net, demand, pv)
    grid = core.Grid(net, pp, tables, buses)
    tout = core.OUTDOOR.copy()
    fixed = core.uncontrolled(tout)
    core.states(*fixed, tout)
    ev, hp, ch, dis = fixed
    all_rows = []
    summaries = []
    for label in LABELS:
        rows = []
        for k in range(96):
            h = k // 4
            baseline = label == LABELS[0]
            x = np.zeros(3) if baseline else ev[:, :, h].sum(axis=1) + hp[:, h]
            storage = 0.0 if baseline else ch[h] - dis[h]
            row = dict(scenario=label, slot=k, hour=h, timestamp=str(timestamps[k]))
            try:
                _, r = grid.solve(k, x, storage)
                r.update(
                    ev_kw=0.0 if baseline else ev[:, :, h].sum(),
                    hp_kw=0.0 if baseline else hp[:, h].sum(),
                    charge_kw=0.0 if baseline else ch[h],
                    discharge_kw=0.0 if baseline else dis[h],
                )
                row.update(r, converged=True, error='')
            except pp.auxiliary.LoadflowNotConverged as exc:
                # A solver failure is recorded, not converted to a voltage/loading result.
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
        summaries.append(
            dict(scenario=label, **{k: v for k, v in classify(g).items() if k != 'scenario'})
        )
        all_rows.append(g)
    return pd.concat(all_rows, ignore_index=True), pd.DataFrame(summaries)


def regression(sums, date):
    ref = (
        pd.read_csv(BASE / 'multiday' / date / 'daily_summary.csv')
        .set_index('scenario')
        .loc[list(LABELS)]
    )
    actual = sums.set_index('scenario').loc[list(LABELS)]
    cols = [c for c in ref.select_dtypes(include='number').columns if c != 'ac_score']
    require(set(cols) <= set(actual.columns), 'Missing regression metrics')
    require(np.allclose(actual[cols], ref[cols], rtol=0, atol=1e-5), '1x stress regression failed')
    return float((actual[cols] - ref[cols]).abs().to_numpy().max())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        '--reference-only',
        action='store_true',
        help='Run only the two 1x checks; do not write to full screen folder',
    )
    args = p.parse_args()
    import pandapower as pp
    import simbench as sb
    from experiment_011_select_days import get_annual, aggregate_kw

    out = BASE / 'stress_screen_reference' if args.reference_only else OUT
    require(not out.exists(), f'Output exists: {out}; preserve or move before repeating')
    manifest = pd.read_csv(MANIFEST, dtype={'date': str})
    base_net = sb.get_simbench_net(core.CODE)
    times, annual = get_annual(base_net)
    buses = json.loads((ROOT / 'results/experiment_009/day_033_der/provenance.json').read_text())[
        'der_buses'
    ]
    require(len(buses) == 3, 'Expected three DER buses')
    records = []
    results = []
    regressions = {}
    for role in ROLES:
        selected = manifest[manifest.role == role]
        require(len(selected) == 1, f'Missing or duplicate role {role}')
        row = selected.iloc[0]
        date = row.date
        ts, tables = slice_day(times, annual, row)
        for el, target in [('load', row.load_kwh), ('sgen', row.generation_kwh)]:
            require(
                np.isclose(
                    aggregate_kw(base_net, tables[el, 'p_mw'], el).sum() / 4,
                    target,
                    atol=1e-5,
                    rtol=0,
                ),
                'Manifest energy mismatch',
            )
        for level in ((1.0,) if args.reference_only else LEVELS):
            demand, pv = (level, 1.0) if role == ROLES[0] else (1.0, level)
            print(f'\nSTART {date}: demand={demand:g}x PV={pv:g}x', flush=True)
            g, s = screen_case(copy.deepcopy(base_net), tables, ts, buses, pp, demand, pv)
            complete = s.converged_quarters.eq(96)
            if complete.any():
                require(
                    np.allclose(
                        s.loc[complete, 'native_load_kwh'], row.load_kwh * demand, atol=1e-5, rtol=0
                    ),
                    'Scaled demand energy mismatch',
                )
                require(
                    np.allclose(
                        s.loc[complete, 'sgen_kwh'], row.generation_kwh * pv, atol=1e-5, rtol=0
                    ),
                    'Scaled PV energy mismatch',
                )
            if level == 1:
                regressions[date] = regression(s, date)
                print('1x REGRESSION PASSED:', regressions[date], flush=True)
            for frame in (g, s):
                frame.insert(0, 'role', role)
                frame.insert(1, 'date', date)
                frame.insert(2, 'demand_multiplier', demand)
                frame.insert(3, 'pv_multiplier', pv)
            results.append(g)
            records.append(s)
            print(
                s[
                    [
                        'scenario',
                        'status',
                        'converged_quarters',
                        'violation_quarters',
                        'voltage_violation_quarters',
                        'line_violation_quarters',
                        'trafo_violation_quarters',
                        'observed_min_vm_pu',
                        'observed_max_vm_pu',
                        'observed_max_trafo_pct',
                    ]
                ]
                .round(5)
                .to_string(index=False),
                flush=True,
            )
    result = pd.concat(results, ignore_index=True)
    summary = pd.concat(records, ignore_index=True)
    require(
        len(result) == (384 if args.reference_only else 1920), 'Incorrect attempted record count'
    )
    out.mkdir(parents=True, exist_ok=False)
    result.to_csv(out / 'quarter_hour_results.csv', index=False)
    summary.to_csv(out / 'screen_summary.csv', index=False)
    meta = dict(
        experiment='011B_screen',
        reference_only=args.reference_only,
        network=core.CODE,
        levels=[1.0] if args.reference_only else list(LEVELS),
        roles=list(ROLES),
        manifest_sha256=sha(MANIFEST),
        core_sha256=sha(Path(core.__file__)),
        script_sha256=sha(Path(__file__)),
        regression_max_abs_difference=regressions,
        der_buses=buses,
        python=sys.version,
        versions={x: version(x) for x in ('numpy', 'pandas', 'pandapower', 'simbench')},
        temperature=core.OUTDOOR.tolist(),
        limitations='Hypothetical one-factor growth scenarios, fixed DER capacities and schedule, no optimisation, no change to network equipment. Nonconverged slots have no valid AC measurements; observed extrema use converged slots only. No daily energies reported for incomplete cases. PV P/Q scaling and nameplate scaling assume unchanged inverter power factor.',
    )
    (out / 'provenance.json').write_text(json.dumps(meta, indent=2, default=str))
    print(
        '\nSTRESS SCREEN SUMMARY\n',
        summary[
            [
                'date',
                'demand_multiplier',
                'pv_multiplier',
                'scenario',
                'status',
                'converged_quarters',
                'violation_quarters',
                'observed_min_vm_pu',
                'observed_max_vm_pu',
                'observed_max_line_pct',
                'observed_max_trafo_pct',
            ]
        ]
        .round(5)
        .to_string(index=False),
    )
    print(
        'Attempted AC records:',
        len(result),
        '| converged:',
        int(result.converged.sum()),
        '| Outputs:',
        out,
    )
    print(
        'EXPERIMENT 011B SCREEN COMPLETE'
        if not args.reference_only
        else 'EXPERIMENT 011B REFERENCE CHECK COMPLETE'
    )


if __name__ == '__main__':
    main()
