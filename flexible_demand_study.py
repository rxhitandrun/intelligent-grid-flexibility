"""Experiments 006 and 007: EV charging and heat pump flexibility.
Place beside pv_location_study.py and daily_power_flow.py. Run:
    python flexible_demand_study.py [--study ev|heat|both]
Synthetic inputs; device-level scheduling followed by balanced AC validation.
No battery or other new flexible device is active in either experiment.
"""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import pandapower as pp
from scipy.optimize import linprog
from pv_location_study import (
    BUS_NAMES,
    P_LOAD_KW,
    POWER_FACTOR,
    V_MIN,
    V_MAX,
    LOADING_MAX,
    TOL,
    build_network,
    check_close,
    regression_check,
)
from daily_power_flow import build_profiles, DT_H
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
PV_KW = 240.0  # concentrated at C, Experiment 004 stress case
N = 24
EPS = 1e-7
EV_EFF = 0.95
EV_CHARGER_KW = 7.0
EV_CAP_KWH = 60.0
EV_ARRIVAL_KWH = 30.0
EV_TARGET_KWH = 42.0
EV_PER_COHORT = 4  # per bus, per arrival window
EV_WINDOWS = {'day': (9, 16), 'evening': (17, 24)}  # [arrival, departure)
# One equivalent heated building group per bus; not a single dwelling.
UA = 1.5  # kW thermal / K
C_TH = 12.0  # kWh thermal / K
HP_MAX_KW = 12.0  # electrical input per group
T_INITIAL = 21.0
OUTDOOR = np.array(
    [5, 5, 4, 4, 4, 4, 5, 5, 6, 7, 8, 9, 10, 10, 10, 9, 8, 7, 6, 5, 5, 5, 5, 5], dtype=float
)
# Illustrative COP, not a calibrated equipment performance curve.
COP = np.clip(2.5 + 0.08 * (OUTDOOR - 2), 2.0, 4.0)
A_TH = np.exp(-UA * DT_H / C_TH)
B_TH = (1 - A_TH) / UA


def close(a, b, label, atol=EPS):
    check_close(a, b, label, atol)


def gross_net(profiles):
    return profiles.demand_kw.to_numpy() - PV_KW * profiles.pv_factor.to_numpy()


def immediate(n, arrival, departure):
    p = np.zeros(N)
    remaining = n * (EV_TARGET_KWH - EV_ARRIVAL_KWH) / EV_EFF
    for h in range(arrival, departure):
        p[h] = min(n * EV_CHARGER_KW, max(remaining / DT_H, 0))
        remaining -= p[h] * DT_H
    close(remaining, 0, 'Immediate charging energy')
    return p


def valley_fill(n, arrival, departure, background):
    """Minimise squared proxy net demand within a cohort's connection window.
    Analytic water filling with a power cap. Not a network-constrained OPF.
    """
    p = np.zeros(N)
    if n == 0:
        return p
    target = n * (EV_TARGET_KWH - EV_ARRIVAL_KWH) / EV_EFF / DT_H
    cap = n * EV_CHARGER_KW
    z = np.asarray(background[arrival:departure], dtype=float)
    if target > cap * len(z) + EPS:
        raise ValueError('Departure target infeasible within connection window')
    lo, hi = z.min(), z.max() + cap
    for _ in range(90):
        level = (lo + hi) / 2
        if np.clip(level - z, 0, cap).sum() < target:
            lo = level
        else:
            hi = level
    p[arrival:departure] = np.clip((lo + hi) / 2 - z, 0, cap)
    close(p.sum(), target, 'Valley-fill energy')
    return p


def ev_schedule(profiles, participation, scenario):
    """Build separate cohort trajectories; vehicles are identical within a cohort."""
    flex_n = int(round(EV_PER_COHORT * participation))
    close(flex_n, EV_PER_COHORT * participation, 'Integer participation')
    fixed_n = EV_PER_COHORT - flex_n
    if not 0 <= flex_n <= EV_PER_COHORT:
        raise ValueError('Invalid participation')
    rows = []
    for cohort, (arrival, departure) in EV_WINDOWS.items():
        fixed = immediate(fixed_n, arrival, departure)
        # Identical per-bus schedules, so one third of feeder net demand
        # is a proxy, NOT the actual local voltage or branch power flow.
        flexible = valley_fill(flex_n, arrival, departure, gross_net(profiles) / 3 + fixed)
        for kind, n, p in [('Immediate', fixed_n, fixed), ('Flexible', flex_n, flexible)]:
            if n == 0:
                continue
            if (p < -EPS).any() or (p > n * EV_CHARGER_KW + EPS).any():
                raise AssertionError('EV converter limits')
            if (np.abs(np.r_[p[:arrival], p[departure:]]) > EPS).any():
                raise AssertionError('EV charging outside connection window')
            e = n * EV_ARRIVAL_KWH
            for h in range(arrival, departure):
                end = e + EV_EFF * p[h] * DT_H
                if not -EPS <= end <= n * EV_CAP_KWH + EPS:
                    raise AssertionError('EV energy limit')
                for bus in BUS_NAMES:
                    rows.append(
                        dict(
                            scenario=scenario,
                            bus=bus,
                            cohort=cohort,
                            mode=kind,
                            vehicles=n,
                            arrival=arrival,
                            departure=departure,
                            hour=h,
                            charge_kw=p[h],
                            energy_start_kwh=e,
                            energy_end_kwh=end,
                            soc_start_pct=100 * e / (n * EV_CAP_KWH),
                            soc_end_pct=100 * end / (n * EV_CAP_KWH),
                        )
                    )
                e = end
            close(e, n * EV_TARGET_KWH, 'Departure energy')
    detail = pd.DataFrame(rows)
    for _, g in detail.groupby(['bus', 'cohort', 'mode']):
        close(g.energy_start_kwh.iloc[0], g.vehicles.iloc[0] * EV_ARRIVAL_KWH, 'Arrival energy')
        close(g.energy_end_kwh.iloc[-1], g.vehicles.iloc[0] * EV_TARGET_KWH, 'Departure energy')
        if not np.allclose(
            g.energy_start_kwh.iloc[1:], g.energy_end_kwh.iloc[:-1], atol=EPS, rtol=0
        ):
            raise AssertionError('EV energy continuity')
        if not np.allclose(
            g.energy_end_kwh - g.energy_start_kwh, EV_EFF * g.charge_kw * DT_H, atol=EPS, rtol=0
        ):
            raise AssertionError('EV energy recurrence')
    allocation = (
        detail.pivot_table(index='hour', columns='bus', values='charge_kw', aggfunc='sum')
        .reindex(index=range(N), columns=BUS_NAMES)
        .fillna(0)
    )
    expected = len(BUS_NAMES) * len(EV_WINDOWS) * EV_PER_COHORT * (EV_TARGET_KWH - EV_ARRIVAL_KWH)
    close(allocation.to_numpy().sum() * DT_H * EV_EFF, expected, 'Total EV battery energy')
    return allocation, detail


def thermal_trajectory(p):
    """Exact one-hour RC update for constant outdoor temperature and heat input."""
    temp = np.empty(N + 1)
    temp[0] = T_INITIAL
    for h in range(N):
        temp[h + 1] = A_TH * temp[h] + (1 - A_TH) * OUTDOOR[h] + B_TH * COP[h] * p[h]
    return temp


def heat_schedule(profiles, mode, low, high, scenario):
    """Fixed thermostat or linear program for a single equivalent building.
    Endpoints use the same temperature; no terminal thermal energy borrowing.
    """
    if mode == 'fixed':
        p = UA * (T_INITIAL - OUTDOOR) / COP
        weights = np.ones(N)
    else:
        base = gross_net(profiles)
        weights = (
            np.ones(N)
            if mode == 'energy'
            else 1 + 2 * (base - base.min()) / (base.max() - base.min())
        )
        # Decision vector: 24 electrical powers, 25 boundary temperatures.
        # T[h+1] - a*T[h] - b*COP[h]*P[h] = (1-a)*Tout[h].
        eq = np.zeros((N, 2 * N + 1))
        for h in range(N):
            eq[h, h] = -B_TH * COP[h]
            eq[h, N + h] = -A_TH
            eq[h, N + h + 1] = 1
        bounds = (
            [(0, HP_MAX_KW)] * N
            + [(T_INITIAL, T_INITIAL)]
            + [(low, high)] * (N - 1)
            + [(T_INITIAL, T_INITIAL)]
        )
        opt = linprog(
            np.r_[weights * DT_H, np.zeros(N + 1)],
            A_eq=eq,
            b_eq=(1 - A_TH) * OUTDOOR,
            bounds=bounds,
            method='highs',
        )
        if not opt.success:
            raise RuntimeError(f'{scenario}: heat scheduling failed: {opt.message}')
        p = np.maximum(opt.x[:N], 0)
        if not np.allclose(thermal_trajectory(p), opt.x[N:], atol=EPS, rtol=0):
            raise AssertionError('Heat LP temperature mismatch')
    t = thermal_trajectory(p)
    if not np.isfinite(np.r_[p, t]).all() or p.min() < -EPS or p.max() > HP_MAX_KW + EPS:
        raise AssertionError('Heat pump power limit')
    if t.min() < low - EPS or t.max() > high + EPS:
        raise AssertionError('Heat comfort violation')
    close(t[0], T_INITIAL, 'Initial temperature')
    close(t[-1], T_INITIAL, 'Terminal temperature')
    # Integrated heat leakage follows the exact RC energy balance.
    thermal = COP * p * DT_H
    delta = C_TH * np.diff(t)
    leakage = thermal - delta
    # Independently integrate the exponential indoor temperature curve.
    equilibrium = OUTDOOR + COP * p / UA
    mean_t = equilibrium + (t[:-1] - equilibrium) * (1 - A_TH) / (UA * DT_H / C_TH)
    check = np.asarray(UA * (mean_t - OUTDOOR) * DT_H)
    if not np.allclose(leakage, check, atol=EPS, rtol=0) or (leakage < -EPS).any():
        raise AssertionError('Thermal heat-loss balance')
    close(thermal.sum(), leakage.sum(), 'Daily cyclic thermal balance')
    allocation = pd.DataFrame({bus: p for bus in BUS_NAMES})
    detail = pd.DataFrame(
        dict(
            scenario=scenario,
            hour=range(N),
            outdoor_c=OUTDOOR,
            cop=COP,
            power_per_group_kw=p,
            indoor_start_c=t[:-1],
            indoor_end_c=t[1:],
            comfort_min_c=low,
            comfort_max_c=high,
            heat_delivered_per_group_kwh=thermal,
            heat_loss_per_group_kwh=leakage,
            thermal_energy_change_per_group_kwh=delta,
            objective_weight=weights,
        )
    )
    return allocation, detail


def solve_added_load(pv_kw, load_scale, extra):
    """Run AC with explicit additional constant-P, unity-PF load at each bus."""
    net, buses = build_network({'C': pv_kw}, load_scale)
    indices = {}
    for bus in BUS_NAMES:
        value = float(extra[bus])
        if not np.isfinite(value) or value < -EPS:
            raise ValueError('Invalid added demand')
        if value > 0:
            indices[bus] = pp.create_load(
                net, bus=buses[bus], p_mw=value / 1000, q_mvar=0.0, name=f'Flexible demand {bus}'
            )
    pp.runpp(net, algorithm='nr', numba=False)
    if not net.converged:
        raise RuntimeError('AC solver did not converge')
    for table, count in dict(
        bus=5, ext_grid=1, trafo=1, line=3, load=3 + len(indices), sgen=int(pv_kw > 0)
    ).items():
        if len(net[table]) != count:
            raise AssertionError(f'Incorrect {table} count')
    for table, cols in dict(
        res_bus=['vm_pu', 'va_degree'],
        res_line=['loading_percent', 'pl_mw', 'ql_mvar', 'p_from_mw'],
        res_trafo=['loading_percent', 'pl_mw', 'ql_mvar'],
        res_ext_grid=['p_mw', 'q_mvar'],
        res_load=['p_mw', 'q_mvar'],
        res_sgen=['p_mw', 'q_mvar'],
    ).items():
        if not np.isfinite(net[table][cols].to_numpy(dtype=float)).all():
            raise AssertionError(f'Non-finite {table}')
    for bus, idx in indices.items():
        close(net.res_load.at[idx, 'p_mw'], extra[bus] / 1000, f'Added P at {bus}', TOL)
        close(net.res_load.at[idx, 'q_mvar'], 0, f'Added Q at {bus}', TOL)
    pg, qg = net.res_ext_grid[['p_mw', 'q_mvar']].sum()
    pl, ql = net.res_load[['p_mw', 'q_mvar']].sum()
    pv, qv = net.res_sgen[['p_mw', 'q_mvar']].sum()
    loss = net.res_line.pl_mw.sum() + net.res_trafo.pl_mw.sum()
    qnet = net.res_line.ql_mvar.sum() + net.res_trafo.ql_mvar.sum()
    base = 3 * P_LOAD_KW * load_scale
    added = sum(extra.values())
    pe = pg + pv - pl - loss
    qe = qg + qv - ql - qnet
    for x, y, label in [
        (pl, (base + added) / 1000, 'Total active load'),
        (ql, base / 1000 * np.tan(np.arccos(POWER_FACTOR)), 'Residential Q'),
        (pv, pv_kw / 1000, 'PV'),
        (qv, 0, 'PV Q'),
        (pe, 0, 'P balance'),
        (qe, 0, 'Q balance'),
    ]:
        close(x, y, label, TOL)
    v = net.res_bus.vm_pu
    lines = net.res_line.loading_percent
    trafo = net.res_trafo.loading_percent
    under, over = v.min() < V_MIN, v.max() > V_MAX
    lo, to = lines.max() > LOADING_MAX, trafo.max() > LOADING_MAX
    row = dict(
        base_kw=base,
        added_kw=added,
        demand_kw=pl * 1000,
        pv_kw=pv * 1000,
        grid_kw=pg * 1000,
        grid_kvar=qg * 1000,
        import_kw=max(pg * 1000, 0),
        export_kw=max(-pg * 1000, 0),
        loss_kw=loss * 1000,
        min_vm_pu=v.min(),
        max_vm_pu=v.max(),
        max_line_pct=lines.max(),
        trafo_pct=trafo.max(),
        undervoltage=under,
        overvoltage=over,
        line_overload=lo,
        trafo_overload=to,
        feasible=not (under or over or lo or to),
        p_error_kw=pe * 1000,
        q_error_kvar=qe * 1000,
    )
    for bus, idx in buses.items():
        row[f'added_{bus}_kw'] = extra[bus]
        row[f'v_{bus}_pu'] = v.at[idx]
    for i, idx in enumerate(net.line.index, 1):
        row[f'cable_{i}_pct'] = lines.at[idx]
        row[f'cable_{i}_from_kw'] = net.res_line.at[idx, 'p_from_mw'] * 1000
    return row


def run_case(profiles, allocation, label):
    if list(allocation.index) != list(range(N)) or list(allocation.columns) != list(BUS_NAMES):
        raise AssertionError('Invalid allocation dimensions')
    rows = []
    for pt in profiles.itertuples(index=False):
        try:
            row = solve_added_load(
                PV_KW * pt.pv_factor, pt.load_factor, allocation.loc[pt.hour].to_dict()
            )
        except Exception as exc:
            raise RuntimeError(f'{label}, hour {pt.hour}: {exc}') from exc
        row.update(scenario=label, hour=pt.hour)
        rows.append(row)
    print(f'Validated: {label}', flush=True)
    return pd.DataFrame(rows)


def verify_reference(base):
    for col, target in [('import_kw', 1388.722), ('export_kw', 654.869), ('loss_kw', 105.053)]:
        close(base[col].sum() * DT_H, target, 'Experiment 004 ' + col, 0.002)
    close((~base.feasible).sum(), 5, 'Experiment 004 violation hours', 0)
    path = ROOT / 'results' / 'experiment_004' / 'hourly_results.csv'
    if path.exists():
        ref = pd.read_csv(path).query('scenario == "240 kW C"').sort_values('hour')
        cols = [
            'grid_kw',
            'grid_kvar',
            'loss_kw',
            'min_vm_pu',
            'max_vm_pu',
            'max_line_pct',
            'trafo_pct',
        ]
        if list(ref.hour) != list(base.hour) or not np.allclose(
            ref[cols], base[cols], atol=1e-7, rtol=0
        ):
            raise AssertionError('Experiment 004 hourly reference mismatch')


def summary(df):
    rows = []
    for label, g in df.groupby('scenario', sort=False):
        if list(g.hour) != list(range(N)):
            raise AssertionError('Missing or duplicate hours')

        def e(col):
            return g[col].sum() * DT_H

        close(e('base_kw'), 2112, 'Original demand', EPS)
        close(e('pv_kw'), 1483.2, 'PV energy', EPS)
        err = e('import_kw') + e('pv_kw') - e('demand_kw') - e('export_kw') - e('loss_kw')
        close(err, 0, 'Daily AC energy balance', N * TOL * 1000 * DT_H)
        close(e('demand_kw'), e('base_kw') + e('added_kw'), 'Load split', N * TOL * 1000 * DT_H)
        expected = ~(g.undervoltage | g.overvoltage | g.line_overload | g.trafo_overload)
        if not expected.equals(g.feasible):
            raise AssertionError('Constraint flags inconsistent')
        rows.append(
            dict(
                scenario=label,
                base_kwh=e('base_kw'),
                added_kwh=e('added_kw'),
                total_demand_kwh=e('demand_kw'),
                pv_kwh=e('pv_kw'),
                import_kwh=e('import_kw'),
                export_kwh=e('export_kw'),
                network_loss_kwh=e('loss_kw'),
                energy_error_kwh=err,
                peak_import_kw=g.import_kw.max(),
                peak_export_kw=g.export_kw.max(),
                min_vm_pu=g.min_vm_pu.min(),
                max_vm_pu=g.max_vm_pu.max(),
                max_line_pct=g.max_line_pct.max(),
                max_trafo_pct=g.trafo_pct.max(),
                violation_h=int((~g.feasible).sum()),
                undervoltage_h=int(g.undervoltage.sum()),
                overvoltage_h=int(g.overvoltage.sum()),
                line_overload_h=int(g.line_overload.sum()),
                trafo_overload_h=int(g.trafo_overload.sum()),
                export_h=int((g.export_kw > TOL * 1000).sum()),
                evening_added_kwh=g.loc[g.hour.between(18, 20), 'added_kw'].sum() * DT_H,
                midday_added_kwh=g.loc[g.hour.between(11, 13), 'added_kw'].sum() * DT_H,
            )
        )
    return pd.DataFrame(rows)


def plot_network(df, path, title):
    fig, axes = plt.subplots(3, 2, figsize=(12, 10), constrained_layout=True)
    fields = [
        ('added_kw', 'Added electrical demand (kW)'),
        ('grid_kw', 'Grid power (+ import, kW)'),
        ('min_vm_pu', 'Minimum voltage (p.u.)'),
        ('max_vm_pu', 'Maximum voltage (p.u.)'),
        ('max_line_pct', 'Maximum cable loading (%)'),
        ('loss_kw', 'Network losses (kW)'),
    ]
    for label, g in df.groupby('scenario', sort=False):
        for ax, (col, yl) in zip(axes.flat, fields):
            ax.plot(g.hour, g[col], marker='.', label=label)
    for ax, (col, yl) in zip(axes.flat, fields):
        ax.set(xlabel='Hour beginning', ylabel=yl)
        ax.set_xticks(range(0, 24, 3))
        ax.grid(alpha=0.25)
    for ax, limit in [
        (axes[0, 1], 0),
        (axes[1, 0], V_MIN),
        (axes[1, 1], V_MAX),
        (axes[2, 0], LOADING_MAX),
    ]:
        ax.axhline(limit, linestyle='--', color='black', linewidth=0.8)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(title)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_device(detail, path, kind):
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), constrained_layout=True)
    if kind == 'ev':
        # One bus, per-vehicle SOC for each non-empty cohort/mode.
        for (label, cohort, mode), g in detail.query('bus == "C"').groupby(
            ['scenario', 'cohort', 'mode'], sort=False
        ):
            x = np.r_[g.hour.iloc[0], g.hour.to_numpy() + 1]
            soc = np.r_[g.soc_start_pct.iloc[0], g.soc_end_pct]
            axes[0].plot(x, soc, marker='.', label=f'{label}: {cohort}/{mode}')
        for label, g in detail.groupby('scenario', sort=False):
            p = g.groupby('hour').charge_kw.sum().reindex(range(N), fill_value=0)
            axes[1].step(range(N), p, where='post', label=label)
        axes[0].set_ylabel('Connected EV SOC (%)')
        axes[0].axhline(70, linestyle='--', color='black', linewidth=0.8)
        axes[1].set_ylabel('Total EV charge (kW)')
    else:
        for label, g in detail.groupby('scenario', sort=False):
            x = np.r_[0, g.hour.to_numpy() + 1]
            t = np.r_[g.indoor_start_c.iloc[0], g.indoor_end_c]
            axes[0].plot(x, t, marker='.', label=label)
            axes[1].step(g.hour, 3 * g.power_per_group_kw, where='post', label=label)
        axes[0].axhline(20, linestyle='--', color='black', linewidth=0.8)
        axes[0].axhline(22, linestyle='--', color='black', linewidth=0.8)
        axes[0].set_ylabel('Indoor temperature (°C)')
        axes[1].set_ylabel('Total heat pump input (kW)')
    for ax in axes:
        ax.set_xlabel('Hour')
        ax.set_xticks(range(0, 25, 3))
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7, ncol=2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def markdown_table(frame):
    def fmt(x):
        return f'{x:.5g}' if isinstance(x, (int, float, np.number)) else str(x)

    return (
        '| '
        + ' | '.join(frame.columns)
        + ' |\n| '
        + ' | '.join(['---'] * len(frame.columns))
        + ' |\n'
        + '\n'.join(
            '| ' + ' | '.join(fmt(x) for x in r) + ' |'
            for r in frame.itertuples(index=False, name=None)
        )
    )


def write_report(kind, s, df, path):
    ev = kind == 'ev'
    number = '006' if ev else '007'
    title = 'EV charging flexibility' if ev else 'Heat pump flexibility'
    method = (
        "At each bus, four identical 60 kWh EVs arrive at 09:00 and leave at 16:00; another four arrive at 17:00 and leave at 24:00. Each has a 7 kW unidirectional charger, 95% charging efficiency, and moves from 50% to 70% SOC. Immediate charging uses maximum available power until its energy requirement is met. Flexible charging uses bounded valley filling of gross feeder net demand divided by three, including immediate charging from non-participants. Participation is 0%, 50%, or 100%. All charging cases deliver 288 kWh to EV batteries (303.158 kWh AC input), with no V2G. Each cohort remains within its connection window."
        if ev
        else "Each residential bus has an identical equivalent heated building group, with thermal conductance 1.5 kW/K, capacitance 12 kWh/K and 12 kW electrical heat pump limit. The exact discrete first-order RC model is T_next = a*T + (1-a)*Tout + (1-a)*COP*P/UA, with a=exp(-UA*dt/C). Synthetic outdoor temperature varies from 4–10°C; COP=clip(2.5+0.08*(Tout-2),2,4). The reference holds 21°C. Linear programs minimise electrical energy (unit weights) or a synthetic weighted-energy objective with weights 1–3 increasing with gross net demand. Comfort is 20–22°C or 20.5–21.5°C. All heated cases start and finish at 21°C. Constant hourly inputs make temperature monotonic within each interval, so endpoint limits also bound the continuous interval in this RC model."
    )
    cols = [
        'scenario',
        'added_kwh',
        'import_kwh',
        'export_kwh',
        'network_loss_kwh',
        'peak_import_kw',
        'min_vm_pu',
        'max_vm_pu',
        'max_line_pct',
        'violation_h',
    ]
    baseline = s.iloc[1]
    best = s.iloc[-1]
    diff = (
        f"Relative to {baseline.scenario}, {best.scenario} changes peak import by {best.peak_import_kw-baseline.peak_import_kw:+.3f} kW, network losses by {best.network_loss_kwh-baseline.network_loss_kwh:+.3f} kWh, evening added demand by {best.evening_added_kwh-baseline.evening_added_kwh:+.3f} kWh and violation duration by {best.violation_h-baseline.violation_h:+d} h."
        if isinstance(best.violation_h, (int, np.integer))
        else f"Relative to {baseline.scenario}, {best.scenario} changes peak import by {best.peak_import_kw-baseline.peak_import_kw:+.3f} kW and violation duration by {best.violation_h-baseline.violation_h:+.0f} h."
    )
    if not ev:
        same_band = s.loc[s.scenario == 'Energy only 20-22 C'].iloc[0]
        diff += f" At the same 20–22°C comfort bounds, weighted scheduling versus energy-only scheduling changes heat-pump input by {best.added_kwh-same_band.added_kwh:+.3f} kWh, evening input by {best.evening_added_kwh-same_band.evening_added_kwh:+.3f} kWh, network losses by {best.network_loss_kwh-same_band.network_loss_kwh:+.3f} kWh and violation duration by {best.violation_h-same_band.violation_h:+.0f} h. These are different temperature trajectories, not identical heat service."
    extra = (
        markdown_table(
            s[
                [
                    'scenario',
                    'ev_battery_gain_kwh',
                    'ev_conversion_loss_kwh',
                    'midday_added_kwh',
                    'evening_added_kwh',
                ]
            ]
        )
        if ev
        else markdown_table(
            s[
                [
                    'scenario',
                    'thermal_delivered_kwh',
                    'thermal_loss_kwh',
                    'min_indoor_c',
                    'max_indoor_c',
                    'final_indoor_c',
                    'midday_added_kwh',
                    'evening_added_kwh',
                ]
            ]
        )
    )
    text = (
        f'''# Experiment {number}: {title}\n\n## Research objective\nQuantify the effect of shifting flexible demand on daily network constraints while preserving the defined consumer service.\n\n## Method\nThe existing synthetic 11 kV/400 V radial feeder uses the Experiment 004 240 kW PV-at-C profile and 2,112 kWh daily background demand. Background demand excludes the newly modelled EVs and heat pumps. No stationary battery is active, so this is an isolated technology comparison. Added devices operate at unity power factor.\n\n{method}\n\nScheduling uses perfect knowledge of the synthetic day and a system-level proxy, not explicit AC network constraints. Every hourly schedule is checked using pandapower Newton–Raphson AC power flow. Limits: 0.95–1.05 p.u. and 100% line/transformer loading.\n\n## Results\n{markdown_table(s[cols])}\n\n### Device service and timing\n{extra}\n\n{diff}\n\nNegative grid power represents export. No-device cases isolate the effect of adding new demand; EV scenarios provide identical delivered battery energy. Heated scenarios meet their specified comfort constraints, but temperature trajectories and delivered heat can differ. Violations are recorded, not discarded; energy totals include all sampled operating points. A lower export or import total is not necessarily a better outcome when demand differs.\n\n## Validation\n- {len(df)} main hourly AC cases, plus prior reference checks.\n- Experiment 002 and 004 regression, connectivity, P/Q residuals, device constraints and daily energy balance.\n- Maximum absolute hourly P residual: {df.p_error_kw.abs().max():.9f} kW.\n- Maximum absolute hourly Q residual: {df.q_error_kvar.abs().max():.9f} kvar.\n- Maximum absolute daily AC energy residual: {s.energy_error_kwh.abs().max():.9f} kWh.\n\n## Limitations\nAll data are synthetic; no measurement or external benchmark validation. The schedules are not network-constrained, stochastic, real-time or economically optimal. Hourly balanced AC snapshots omit phase imbalance and sub-hourly effects. '''
        + (
            "Identical vehicle sessions, continuous aggregate power, no individual diversity, charger standby losses, battery ageing, transport uncertainty or V2G."
            if ev
            else "Identical single-zone equivalent buildings, simple COP curve, no internal/solar heat gains, hot water, compressor cycling, defrost or building-specific calibration. Flexible temperature bands change heat demand; energy-only comparison helps separate comfort relaxation from shifting."
        )
        + f'''\n\n## Reproduce\n`python flexible_demand_study.py --study {kind}`\n\nOutputs: `results/experiment_{number}/` (hourly, daily, violation and device CSVs, figures).\n\n![Network results](../results/experiment_{number}/network_results.png)\n\n![Device schedule](../results/experiment_{number}/device_schedule.png)\n\n## Method references\n- [pandapower 3.5.6 load element](https://pandapower.readthedocs.io/en/v3.5.6/elements/load.html).\n'''
        + (
            "- [Electric Vehicle Charging in Smart Grid: Optimality and Valley-Filling Algorithms](https://repository.sutd.edu.sg/esploro/outputs/journalArticle/Electric-Vehicle-Charging-in-Smart-Grid/9911048809846), background on valley filling; not a reproduction of that paper.\n"
            if ev
            else "- [Assessment of the thermal energy flexibility of residential buildings with heat pumps under various electric tariff designs](https://www.sciencedirect.com/science/article/pii/S0378778823004875), background on RC models and scheduling; not a reproduction of that paper.\n"
        )
    )
    path.write_text(text, encoding='utf-8')


def run_study(profiles, base, kind):
    ev = kind == 'ev'
    number = '006' if ev else '007'
    print(
        f'\n--- EXPERIMENT {number}: {"EV CHARGING" if ev else "HEAT PUMP FLEXIBILITY"} ---',
        flush=True,
    )
    cases = [base.copy()]
    details = []
    if ev:
        designs = [('Immediate EV', 0), ('50% flexible EV', 0.5), ('100% flexible EV', 1)]
        for label, f in designs:
            allocation, detail = ev_schedule(profiles, f, label)
            cases.append(run_case(profiles, allocation, label))
            details.append(detail)
    else:
        designs = [
            ('Fixed 21 C', 'fixed', 21, 21),
            ('Energy only 20-22 C', 'energy', 20, 22),
            ('Flexible 20.5-21.5 C', 'weighted', 20.5, 21.5),
            ('Flexible 20-22 C', 'weighted', 20, 22),
        ]
        for label, mode, lo, hi in designs:
            allocation, detail = heat_schedule(profiles, mode, lo, hi, label)
            cases.append(run_case(profiles, allocation, label))
            details.append(detail)
    df = pd.concat(cases, ignore_index=True)
    detail = pd.concat(details, ignore_index=True)
    s = summary(df)
    if len(df) != (len(designs) + 1) * N or df.duplicated(['scenario', 'hour']).any():
        raise AssertionError('Scenario coverage')
    if ev:
        s['ev_battery_gain_kwh'] = s.added_kwh * EV_EFF
        s['ev_conversion_loss_kwh'] = s.added_kwh * (1 - EV_EFF)
        for row in s.iloc[1:].itertuples():
            close(row.ev_battery_gain_kwh, 288, 'Matched EV service', 1e-6)
            close(
                row.import_kwh
                + row.pv_kwh
                - row.base_kwh
                - row.export_kwh
                - row.network_loss_kwh
                - row.ev_battery_gain_kwh
                - row.ev_conversion_loss_kwh,
                0,
                'EV whole energy balance',
                N * TOL * 1000,
            )
    else:
        metrics = []
        for label, g in detail.groupby('scenario', sort=False):
            thermal = 3 * g.heat_delivered_per_group_kwh.sum()
            loss = 3 * g.heat_loss_per_group_kwh.sum()
            close(thermal, loss, 'Whole building thermal balance', EPS)
            close(
                s.loc[s.scenario == label, 'added_kwh'].iloc[0],
                3 * g.power_per_group_kw.sum() * DT_H,
                'HP AC consumption',
                EPS,
            )
            metrics.append(
                dict(
                    scenario=label,
                    thermal_delivered_kwh=thermal,
                    thermal_loss_kwh=loss,
                    min_indoor_c=min(g.indoor_start_c.min(), g.indoor_end_c.min()),
                    max_indoor_c=max(g.indoor_start_c.max(), g.indoor_end_c.max()),
                    final_indoor_c=g.indoor_end_c.iloc[-1],
                )
            )
        s = s.merge(pd.DataFrame(metrics), on='scenario', how='left', sort=False)
    output = ROOT / 'results' / f'experiment_{number}'
    output.mkdir(parents=True, exist_ok=True)
    df.to_csv(output / 'hourly_results.csv', index=False)
    s.to_csv(output / 'daily_summary.csv', index=False)
    df.loc[~df.feasible].to_csv(output / 'violations.csv', index=False)
    detail.to_csv(output / 'device_schedule.csv', index=False)
    plot_network(
        df,
        output / 'network_results.png',
        f'Experiment {number}: {"EV" if ev else "Heat pump"} network results',
    )
    plot_device(detail, output / 'device_schedule.png', kind)
    docs = ROOT / 'docs'
    docs.mkdir(exist_ok=True)
    write_report(
        kind,
        s,
        df,
        docs / f'experiment_{number}_{"ev_flexibility" if ev else "heat_pump_flexibility"}.md',
    )
    print('\n--- DAILY ENERGY (kWh) ---')
    print(
        s[
            [
                'scenario',
                'added_kwh',
                'import_kwh',
                'export_kwh',
                'network_loss_kwh',
                'midday_added_kwh',
                'evening_added_kwh',
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print('\n--- NETWORK LIMITS ---')
    print(
        s[
            [
                'scenario',
                'peak_import_kw',
                'min_vm_pu',
                'max_vm_pu',
                'max_line_pct',
                'max_trafo_pct',
                'violation_h',
                'undervoltage_h',
                'overvoltage_h',
                'line_overload_h',
                'trafo_overload_h',
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    print('\n--- DEVICE SERVICE ---')
    print(
        s[
            ['scenario']
            + (
                ['ev_battery_gain_kwh', 'ev_conversion_loss_kwh']
                if ev
                else [
                    'thermal_delivered_kwh',
                    'thermal_loss_kwh',
                    'min_indoor_c',
                    'max_indoor_c',
                    'final_indoor_c',
                ]
            )
        ]
        .round(5)
        .to_string(index=False)
    )
    print(f'Validated {len(df)} hourly cases (includes shared reference).')
    print(f'Maximum hourly P residual: {df.p_error_kw.abs().max():.9f} kW')
    print(f'Maximum hourly Q residual: {df.q_error_kvar.abs().max():.9f} kvar')
    print(f'Maximum daily energy residual: {s.energy_error_kwh.abs().max():.9f} kWh')
    print(f'Outputs: {output}')
    return s


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study', choices=['ev', 'heat', 'both'], default='both')
    args = parser.parse_args()
    if DT_H != 1 or N != 24:
        raise ValueError('Expected original hourly profiles')
    profiles = build_profiles()
    regression_check()
    base = run_case(
        profiles, pd.DataFrame(0.0, index=range(N), columns=BUS_NAMES), 'No added device'
    )
    verify_reference(base)
    print('Experiment 002 and 004 reference checks passed.')
    for kind in (['ev', 'heat'] if args.study == 'both' else [args.study]):
        run_study(profiles, base, kind)
    count = 192 if args.study == 'both' else (96 if args.study == 'ev' else 120)
    print(
        f'\nCompleted {count} main AC solver calls (shared reference solved once), plus regression checks.'
    )
    print('Review the generated reports and violations before committing.')


if __name__ == '__main__':
    main()
