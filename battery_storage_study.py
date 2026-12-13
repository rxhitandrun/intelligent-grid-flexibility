"""Experiment 005: battery sizing and location on a synthetic feeder.
Run alongside pv_location_study.py and daily_power_flow.py.
Fixed-window heuristic (not OPF); every setpoint is checked by AC power flow.
"""

from pathlib import Path
from dataclasses import dataclass

import numpy as np
import pandas as pd
import pandapower as pp
from pv_location_study import (
    BUS_NAMES,
    P_LOAD_KW,
    POWER_FACTOR,
    V_MIN,
    V_MAX,
    LOADING_MAX,
    TOL,
    build_network,
    solve_case,
    check_close,
    regression_check,
)
from daily_power_flow import build_profiles, DT_H
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / 'results' / 'experiment_005'
PV_CAP_KW = 240.0
ETA_C = ETA_D = 0.95
SOC_MIN, SOC_MAX, SOC_INITIAL = 0.20, 0.90, 0.20
CHARGE_HOURS = (11, 12, 13)
DISCHARGE_HOURS = (18, 19, 20)
EPS = 1e-8  # kW or kWh for schedule arithmetic


@dataclass(frozen=True)
class Battery:
    bus: str
    power_kw: float
    energy_kwh: float

    def __post_init__(self):
        if self.bus not in BUS_NAMES:
            raise ValueError('Unknown battery bus')
        if not all(np.isfinite(x) and x > 0 for x in (self.power_kw, self.energy_kwh)):
            raise ValueError('Positive finite power and energy ratings required')

    @property
    def label(self):
        return f'{self.bus} {self.power_kw:g} kW / {self.energy_kwh:g} kWh'


def make_schedule(profiles, battery):
    """Charge evenly in surplus hours, discharge evenly at evening peak.
    Positive p_storage_kw = charging; negative = discharging.
    Both initial and terminal energy are fixed at SOC_INITIAL.
    """
    n = len(profiles)
    if list(profiles.hour) != list(range(24)) or DT_H != 1.0:
        raise ValueError('Expected original 24 one-hour profiles')
    p = np.zeros(n)
    if battery is None:
        return pd.DataFrame(
            dict(
                hour=profiles.hour,
                charge_kw=p,
                discharge_kw=p,
                storage_kw=p,
                energy_start_kwh=p,
                energy_end_kwh=p,
                soc_start_pct=p,
                soc_end_pct=p,
                battery_loss_kw=p,
            )
        )
    e_initial = SOC_INITIAL * battery.energy_kwh
    e_max = SOC_MAX * battery.energy_kwh
    # Limit equal charging setpoints by gross feeder surplus, converter,
    # energy headroom and ability to return to the initial energy by 21:00.
    surplus = (PV_CAP_KW * profiles.pv_factor - profiles.demand_kw).to_numpy()
    charge = max(
        0.0,
        min(
            battery.power_kw,
            min(surplus[list(CHARGE_HOURS)]),
            (e_max - e_initial) / (ETA_C * len(CHARGE_HOURS) * DT_H),
            battery.power_kw * len(DISCHARGE_HOURS) / (ETA_C * ETA_D * len(CHARGE_HOURS)),
        ),
    )
    discharge = charge * ETA_C * ETA_D * len(CHARGE_HOURS) / len(DISCHARGE_HOURS)
    p[list(CHARGE_HOURS)] = charge
    p[list(DISCHARGE_HOURS)] = -discharge
    e = e_initial
    rows = []
    for hour, storage_kw in enumerate(p):
        c, d = max(storage_kw, 0.0), max(-storage_kw, 0.0)
        e_next = e + (ETA_C * c - d / ETA_D) * DT_H
        loss = (1 - ETA_C) * c + (1 / ETA_D - 1) * d
        rows.append(
            dict(
                hour=hour,
                charge_kw=c,
                discharge_kw=d,
                storage_kw=storage_kw,
                energy_start_kwh=e,
                energy_end_kwh=e_next,
                soc_start_pct=100 * e / battery.energy_kwh,
                soc_end_pct=100 * e_next / battery.energy_kwh,
                battery_loss_kw=loss,
            )
        )
        e = e_next
    schedule = pd.DataFrame(rows)
    validate_schedule(schedule, battery)
    return schedule


def validate_schedule(s, b):
    """Independent checks of each interval and the complete battery cycle."""
    if not np.isfinite(s.select_dtypes(include='number')).all().all():
        raise AssertionError('Nonfinite battery schedule')
    if (s.charge_kw < 0).any() or (s.discharge_kw < 0).any():
        raise AssertionError('Negative charge/discharge magnitude')
    if ((s.charge_kw > EPS) & (s.discharge_kw > EPS)).any():
        raise AssertionError('Simultaneous charging and discharging')
    if s[['charge_kw', 'discharge_kw']].max().max() > b.power_kw + EPS:
        raise AssertionError('Converter limit violated')
    if not np.allclose(s.storage_kw, s.charge_kw - s.discharge_kw, atol=EPS, rtol=0):
        raise AssertionError('Storage sign mismatch')
    e = np.r_[s.energy_start_kwh.to_numpy(), s.energy_end_kwh.iloc[-1]]
    if e.min() < SOC_MIN * b.energy_kwh - EPS or e.max() > SOC_MAX * b.energy_kwh + EPS:
        raise AssertionError('Energy limit violated')
    if not np.allclose(s.energy_start_kwh.iloc[1:], s.energy_end_kwh.iloc[:-1], atol=EPS, rtol=0):
        raise AssertionError('Energy continuity failed')
    if not np.allclose(
        s.energy_end_kwh - s.energy_start_kwh,
        (ETA_C * s.charge_kw - s.discharge_kw / ETA_D) * DT_H,
        atol=EPS,
        rtol=0,
    ):
        raise AssertionError('State of charge equation failed')
    check_close(e[0], SOC_INITIAL * b.energy_kwh, 'Initial energy', EPS)
    check_close(e[-1], e[0], 'Terminal energy', EPS)
    check_close(
        (s.charge_kw - s.discharge_kw - s.battery_loss_kw).sum() * DT_H,
        e[-1] - e[0],
        'Battery energy balance',
        EPS,
    )


def solve_storage_case(pv_kw, load_scale, battery, storage_kw, soc_pct):
    """Reuse the validated feeder and add one explicit pandapower storage.
    P/Q balance includes storage separately from original residential loads.
    """
    net, buses = build_network({'C': pv_kw}, load_scale)
    if battery is not None:
        pp.create_storage(
            net,
            bus=buses[battery.bus],
            p_mw=storage_kw / 1000,
            max_e_mwh=battery.energy_kwh / 1000,
            min_e_mwh=SOC_MIN * battery.energy_kwh / 1000,
            soc_percent=soc_pct,
            sn_mva=battery.power_kw / 1000,
            q_mvar=0.0,
            name='Battery',
        )
    pp.runpp(net, algorithm='nr', numba=False)
    if not net.converged:
        raise RuntimeError('AC power flow failed')
    counts = dict(
        bus=5,
        ext_grid=1,
        trafo=1,
        line=3,
        load=3,
        sgen=int(pv_kw > 0),
        storage=int(battery is not None),
    )
    for table, count in counts.items():
        if len(net[table]) != count:
            raise AssertionError(f'Wrong component count: {table}')
    for table, fields in dict(
        res_bus=['vm_pu', 'va_degree'],
        res_line=['pl_mw', 'ql_mvar', 'loading_percent', 'p_from_mw'],
        res_trafo=['pl_mw', 'ql_mvar', 'loading_percent'],
        res_ext_grid=['p_mw', 'q_mvar'],
        res_load=['p_mw', 'q_mvar'],
        res_sgen=['p_mw', 'q_mvar'],
        res_storage=['p_mw', 'q_mvar'],
    ).items():
        if not np.isfinite(net[table][fields].to_numpy(dtype=float)).all():
            raise AssertionError(f'Nonfinite {table} results')
    pg, qg = net.res_ext_grid[['p_mw', 'q_mvar']].sum()
    pl, ql = net.res_load[['p_mw', 'q_mvar']].sum()
    pv, qv = net.res_sgen[['p_mw', 'q_mvar']].sum()
    ps, qs = net.res_storage[['p_mw', 'q_mvar']].sum()
    loss = net.res_line.pl_mw.sum() + net.res_trafo.pl_mw.sum()
    qnet = net.res_line.ql_mvar.sum() + net.res_trafo.ql_mvar.sum()
    pe, qe = pg + pv - pl - ps - loss, qg + qv - ql - qs - qnet
    for a, b, label in [
        (pl, 3 * P_LOAD_KW * load_scale / 1000, 'Load'),
        (ql, pl * np.tan(np.arccos(POWER_FACTOR)), 'Load Q'),
        (pv, pv_kw / 1000, 'PV'),
        (qv, 0.0, 'PV Q'),
        (ps, storage_kw / 1000, 'Battery P'),
        (qs, 0.0, 'Battery Q'),
        (pe, 0.0, 'AC P balance'),
        (qe, 0.0, 'AC Q balance'),
    ]:
        check_close(a, b, label, TOL)
    v, lines, trafo = net.res_bus.vm_pu, net.res_line.loading_percent, net.res_trafo.loading_percent
    under, over = bool(v.min() < V_MIN), bool(v.max() > V_MAX)
    line_over, trafo_over = bool(lines.max() > LOADING_MAX), bool(trafo.max() > LOADING_MAX)
    row = dict(
        demand_kw=pl * 1000,
        pv_kw=pv * 1000,
        grid_kw=pg * 1000,
        grid_kvar=qg * 1000,
        import_kw=max(pg * 1000, 0.0),
        export_kw=max(-pg * 1000, 0.0),
        loss_kw=loss * 1000,
        min_vm_pu=v.min(),
        max_vm_pu=v.max(),
        max_line_pct=lines.max(),
        trafo_pct=trafo.max(),
        undervoltage=under,
        overvoltage=over,
        line_overload=line_over,
        trafo_overload=trafo_over,
        feasible=not (under or over or line_over or trafo_over),
        p_error_kw=pe * 1000,
        q_error_kvar=qe * 1000,
    )
    for name, bus in buses.items():
        row[f'v_{name}_pu'] = v.at[bus]
    for i, idx in enumerate(net.line.index, 1):
        row[f'cable_{i}_pct'] = lines.at[idx]
        row[f'cable_{i}_from_kw'] = net.res_line.at[idx, 'p_from_mw'] * 1000
    return row


def run_case(profiles, battery):
    schedule = make_schedule(profiles, battery)
    label = battery.label if battery else 'No battery'
    rows = []
    for point, action in zip(profiles.itertuples(index=False), schedule.itertuples(index=False)):
        try:
            row = solve_storage_case(
                PV_CAP_KW * point.pv_factor,
                point.load_factor,
                battery,
                action.storage_kw,
                action.soc_start_pct,
            )
        except Exception as exc:
            raise RuntimeError(f'{label}, hour {point.hour}: {exc}') from exc
        row.update(
            action._asdict(),
            scenario=label,
            bus=battery.bus if battery else 'None',
            power_kw=battery.power_kw if battery else 0.0,
            energy_kwh=battery.energy_kwh if battery else 0.0,
        )
        rows.append(row)
    return pd.DataFrame(rows)


def verify_reference(baseline, profiles):
    # Independently compare zero-storage solver with the original function.
    keys = [
        'grid_kw',
        'grid_kvar',
        'loss_kw',
        'min_vm_pu',
        'max_vm_pu',
        'max_line_pct',
        'trafo_pct',
    ]
    for pt, row in zip(profiles.itertuples(index=False), baseline.itertuples(index=False)):
        reference = solve_case({'C': PV_CAP_KW * pt.pv_factor}, pt.load_factor)
        for key in keys:
            check_close(
                getattr(row, key), reference[key], f'No battery hour {pt.hour}: {key}', 1e-7
            )
    for key, value, tol in [
        ('import_kw', 1388.722, 0.002),
        ('export_kw', 654.869, 0.002),
        ('loss_kw', 105.053, 0.002),
    ]:
        check_close(baseline[key].sum() * DT_H, value, 'Published daily ' + key, tol)
    check_close((~baseline.feasible).sum(), 5, 'Published violation hours', 0.0)
    published = ROOT / 'results' / 'experiment_004' / 'hourly_results.csv'
    if published.exists():
        old = pd.read_csv(published).query('scenario == "240 kW C"').sort_values('hour')
        if list(old.hour) != list(baseline.hour) or not np.allclose(
            old[keys], baseline[keys], rtol=0, atol=1e-7
        ):
            raise AssertionError('Published hourly reference mismatch')


def summarise(df):
    rows = []
    for label, g in df.groupby('scenario', sort=False):
        if list(g.hour) != list(range(24)):
            raise AssertionError(f'Missing/duplicate hours: {label}')

        def energy(col):
            return float(g[col].sum() * DT_H)

        demand, pv, imp, exp, loss, c, d, bl = [
            energy(k)
            for k in (
                'demand_kw',
                'pv_kw',
                'import_kw',
                'export_kw',
                'loss_kw',
                'charge_kw',
                'discharge_kw',
                'battery_loss_kw',
            )
        ]
        delta = g.energy_end_kwh.iloc[-1] - g.energy_start_kwh.iloc[0]
        error = imp + pv + d - demand - exp - loss - c
        whole_error = imp + pv - demand - exp - loss - bl - delta
        check_close(demand, 2112.0, 'Daily load', 1e-6)
        check_close(pv, 1483.2, 'Daily PV', 1e-6)
        check_close(error, 0.0, 'Daily AC energy balance', 24 * TOL * 1000 * DT_H)
        check_close(whole_error, 0.0, 'Whole-system energy balance', 24 * TOL * 1000 * DT_H)
        check_close(delta, 0.0, 'Cyclic battery energy', EPS)
        if (g.charge_kw > EPS).any() and (g.loc[g.charge_kw > EPS, 'grid_kw'] > TOL * 1000).any():
            raise AssertionError(
                'Unexpected feeder import while charging in selected surplus hours'
            )
        rows.append(
            dict(
                scenario=label,
                bus=g.bus.iloc[0],
                power_kw=g.power_kw.iloc[0],
                energy_kwh=g.energy_kwh.iloc[0],
                demand_kwh=demand,
                pv_kwh=pv,
                import_kwh=imp,
                export_kwh=exp,
                network_loss_kwh=loss,
                charge_kwh=c,
                discharge_kwh=d,
                battery_loss_kwh=bl,
                total_loss_kwh=loss + bl,
                initial_energy_kwh=g.energy_start_kwh.iloc[0],
                final_energy_kwh=g.energy_end_kwh.iloc[-1],
                min_soc_pct=g.soc_end_pct.min(),
                max_soc_pct=g.soc_end_pct.max(),
                peak_import_kw=g.import_kw.max(),
                peak_export_kw=g.export_kw.max(),
                min_vm_pu=g.min_vm_pu.min(),
                max_vm_pu=g.max_vm_pu.max(),
                max_line_pct=g.max_line_pct.max(),
                max_trafo_pct=g.trafo_pct.max(),
                feasible_h=int(g.feasible.sum()),
                violation_h=int((~g.feasible).sum()),
                undervoltage_h=int(g.undervoltage.sum()),
                overvoltage_h=int(g.overvoltage.sum()),
                line_overload_h=int(g.line_overload.sum()),
                trafo_overload_h=int(g.trafo_overload.sum()),
                energy_error_kwh=whole_error,
            )
        )
    return pd.DataFrame(rows)


def plots(df, summary, output):
    labels = ['No battery', 'A 90 kW / 300 kWh', 'B 90 kW / 300 kWh', 'C 90 kW / 300 kWh']
    fields = [
        ('grid_kw', 'Grid power (kW)'),
        ('storage_kw', 'Battery power (+ charge, kW)'),
        ('soc_end_pct', 'End-of-hour SOC (%)'),
        ('min_vm_pu', 'Minimum voltage (p.u.)'),
        ('max_vm_pu', 'Maximum voltage (p.u.)'),
        ('max_line_pct', 'Maximum cable loading (%)'),
    ]
    fig, axes = plt.subplots(3, 2, figsize=(12, 10), constrained_layout=True)
    for label in labels:
        g = df[df.scenario == label]
        for ax, (col, yl) in zip(axes.flat, fields):
            if col == 'soc_end_pct' and label == 'No battery':
                continue
            ax.plot(g.hour, g[col], marker='.', label=label)
    for ax, (col, yl) in zip(axes.flat, fields):
        ax.set(xlabel='Hour beginning', ylabel=yl)
        ax.set_xticks(range(0, 24, 3))
        ax.grid(alpha=0.25)
    for ax, limit in [
        (axes[0, 0], 0),
        (axes[1, 0], 100 * SOC_MIN),
        (axes[1, 0], 100 * SOC_MAX),
        (axes[1, 1], V_MIN),
        (axes[2, 0], V_MAX),
        (axes[2, 1], LOADING_MAX),
    ]:
        ax.axhline(limit, color='black', linestyle='--', linewidth=0.8)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle('Experiment 005: equal battery ratings at different locations')
    fig.savefig(output / 'battery_placement.png', dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
    for p, g in summary[summary.bus == 'C'].groupby('power_kw'):
        g = g.sort_values('energy_kwh')
        axes[0].plot(g.energy_kwh, g.violation_h, marker='o', label=f'{p:g} kW')
        axes[1].plot(g.energy_kwh, g.total_loss_kwh, marker='o', label=f'{p:g} kW')
    for ax, yl in zip(axes, ['Violation hours', 'Network + battery losses (kWh)']):
        ax.set(xlabel='Battery energy rating (kWh)', ylabel=yl)
        ax.grid(alpha=0.25)
        ax.legend()
    fig.suptitle('Bus C: independent power and energy rating sensitivity')
    fig.savefig(output / 'battery_sizing.png', dpi=180)
    plt.close(fig)


def write_report(summary, df, path):
    cols = [
        'scenario',
        'charge_kwh',
        'discharge_kwh',
        'network_loss_kwh',
        'battery_loss_kwh',
        'import_kwh',
        'export_kwh',
        'min_vm_pu',
        'max_vm_pu',
        'max_line_pct',
        'violation_h',
    ]
    table = summary[cols]
    header = '| ' + ' | '.join(cols) + ' |\n| ' + ' | '.join(['---'] * len(cols)) + ' |'
    lines = [header]
    for row in table.itertuples(index=False, name=None):
        lines.append(
            '| ' + ' | '.join(str(x) if isinstance(x, str) else f'{x:.4f}' for x in row) + ' |'
        )
    feasible = summary[(summary.power_kw > 0) & (summary.violation_h == 0)]
    conclusion = (
        'Fully feasible sampled configurations: ' + ', '.join(feasible.scenario) + '.'
        if len(feasible)
        else 'No sampled battery configuration eliminated all violations.'
    )
    text = f'''# Experiment 005: Battery energy storage, placement and sizing

## Research question
Can a time-coupled battery schedule reduce midday PV export constraints and evening undervoltage on the Experiment 004 feeder?

## Method
The existing synthetic 11 kV/400 V balanced radial feeder and original 24-hour profiles are unchanged. PV is concentrated at C (240 kW peak). A no-battery baseline is compared with nine combinations of 30/60/90 kW converter rating and 90/180/300 kWh nominal energy at C, plus 90 kW/300 kWh at A and B. All ratings are illustrative. Charging is positive in pandapower's storage convention. The battery is modelled as a fixed-P, zero-Q storage element. The state equation is E(t+1) = E(t) + 0.95 Pcharge dt - Pdischarge dt / 0.95. Initial and terminal SOC are both 20%, allowed SOC is 20–90%, and hourly charge/discharge cannot exceed the converter rating. Fixed charging windows 11–13 and discharging windows 18–20 (hours beginning) are based on Experiment 004; setpoints are sized to respect energy headroom, gross PV surplus, converter rating and terminal energy. No simultaneous charge/discharge. This is a deterministic rule-based dispatch, not optimal power flow or a real-time controller. No PV curtailment or reactive support is used.

## Results
{chr(10).join(lines)}

{conclusion} These are sampled configurations under a single schedule and day, not an economically optimal or guaranteed minimum battery size. Infeasible cases are retained for analysis. Equal-rating placement cases have identical battery energy trajectories; their electrical outcomes can differ because of feeder impedance. Charging/discharging losses must be included separately from cable and transformer losses.

## Validation
The original five-bus regression and the 24-hour 240 kW C baseline were reproduced. All {len(df)} main hourly AC cases passed component, finite-result, load, PV, storage and P/Q balance checks. State continuity, power and energy constraints, non-simultaneity and cyclic terminal energy were checked for each battery configuration. Maximum hourly P residual: {df.p_error_kw.abs().max():.9g} kW. Maximum hourly Q residual: {df.q_error_kvar.abs().max():.9g} kvar. Maximum daily whole-system residual: {summary.energy_error_kwh.abs().max():.9g} kWh. Constraint violations are assessed separately using 0.95–1.05 p.u. and 100% equipment loading.

## Limitations
Single synthetic day with identical residential demand shapes; balanced steady-state hourly snapshots; fixed grid voltage; no degradation, standby losses, inverter Q capability, power electronics dynamics, electricity prices, battery capital costs or uncertainty. The rule uses known profiles and previously identified problem hours, not real-time measurement feedback. Network feasibility applies only to sampled hours. No claim of real-world storage sizing or service deliverability.

## Reproduction
Run `python battery_storage_study.py` beside the previous scripts in the pinned project environment. Results: `results/experiment_005/`. See the [pandapower storage element documentation](https://pandapower.readthedocs.io/en/v3.5.1/elements/storage.html) for the sign convention and external SOC update.

![Battery placement](../results/experiment_005/battery_placement.png)

![Battery sizing](../results/experiment_005/battery_sizing.png)
'''
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding='utf-8')


def main():
    print('--- EXPERIMENT 005: BATTERY STORAGE ---', flush=True)
    regression_check()
    profiles = build_profiles()
    baseline = run_case(profiles, None)
    verify_reference(baseline, profiles)
    print('Experiment 002 and 004 reference checks passed.', flush=True)
    batteries = [Battery('C', p, e) for p in (30, 60, 90) for e in (90, 180, 300)]
    batteries.extend(Battery(bus, 90, 300) for bus in ('A', 'B'))
    cases = [baseline]
    for b in batteries:
        cases.append(run_case(profiles, b))
        print('Validated:', b.label, flush=True)
    df = pd.concat(cases, ignore_index=True)
    if len(df) != 24 * (len(batteries) + 1) or df.duplicated(['scenario', 'hour']).any():
        raise AssertionError('Missing or duplicated operating points')
    for b in batteries:
        g = df[df.scenario == b.label].reset_index(drop=True)
        idle = g.storage_kw.abs() <= EPS
        keys = ['grid_kw', 'loss_kw', 'min_vm_pu', 'max_vm_pu', 'max_line_pct', 'trafo_pct']
        if not np.allclose(g.loc[idle, keys], baseline.loc[idle, keys], rtol=0, atol=1e-7):
            raise AssertionError(f'Idle battery changes electrical result: {b.label}')
    for bus in ('A', 'B'):
        g = df[df.scenario == Battery(bus, 90, 300).label]
        c = df[df.scenario == Battery('C', 90, 300).label]
        if not np.allclose(
            g[['storage_kw', 'energy_end_kwh']],
            c[['storage_kw', 'energy_end_kwh']],
            rtol=0,
            atol=EPS,
        ):
            raise AssertionError('Equal-rating placement schedule differs')
    summary = summarise(df)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUTPUT / 'hourly_results.csv', index=False)
    summary.to_csv(OUTPUT / 'daily_summary.csv', index=False)
    df.loc[~df.feasible].to_csv(OUTPUT / 'violations.csv', index=False)
    plots(df, summary, OUTPUT)
    write_report(summary, df, ROOT / 'docs' / 'experiment_005_battery_storage.md')
    print('\n--- DAILY ENERGY (kWh) ---')
    print(
        summary[
            [
                'scenario',
                'charge_kwh',
                'discharge_kwh',
                'import_kwh',
                'export_kwh',
                'network_loss_kwh',
                'battery_loss_kwh',
                'total_loss_kwh',
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print('\n--- NETWORK AND BATTERY LIMITS ---')
    print(
        summary[
            [
                'scenario',
                'min_vm_pu',
                'max_vm_pu',
                'max_line_pct',
                'max_trafo_pct',
                'min_soc_pct',
                'max_soc_pct',
                'violation_h',
                'undervoltage_h',
                'overvoltage_h',
                'line_overload_h',
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    print('\n--- FULLY FEASIBLE TESTED BATTERIES ---')
    print(
        summary.loc[(summary.power_kw > 0) & (summary.violation_h == 0), 'scenario'].to_string(
            index=False
        )
    )
    print(f'\nValidated {len(df)} main hourly power flows (plus reference checks).')
    print(f'Maximum hourly P residual: {df.p_error_kw.abs().max():.9f} kW')
    print(f'Maximum hourly Q residual: {df.q_error_kvar.abs().max():.9f} kvar')
    print(f'Maximum daily energy residual: {summary.energy_error_kwh.abs().max():.9f} kWh')
    print('Outputs:', OUTPUT)


if __name__ == '__main__':
    main()
