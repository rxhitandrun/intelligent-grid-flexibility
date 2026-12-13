"""Experiment 008: coordinated DER scheduling with sequential AC sensitivities.
Run beside Experiments 003--007: python coordinated_der_study.py
Synthetic 24-hour feeder. LP schedules are checked against nonlinear AC power flow;
this is a sequential linear approximation, not a globally optimal AC OPF.
"""

from pathlib import Path
from dataclasses import dataclass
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
from battery_storage_study import (
    Battery,
    make_schedule,
    validate_schedule,
    ETA_C,
    ETA_D,
    SOC_MIN,
    SOC_MAX,
    SOC_INITIAL,
    CHARGE_HOURS,
    DISCHARGE_HOURS,
)
from flexible_demand_study import (
    EV_WINDOWS,
    EV_PER_COHORT,
    EV_EFF,
    EV_CHARGER_KW,
    EV_ARRIVAL_KWH,
    EV_TARGET_KWH,
    EV_CAP_KWH,
    HP_MAX_KW,
    T_INITIAL,
    OUTDOOR,
    COP,
    A_TH,
    B_TH,
    C_TH,
    UA,
    ev_schedule,
    heat_schedule,
    thermal_trajectory,
    verify_reference,
)
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results' / 'experiment_008'
N = 24
B = 3
K = len(EV_WINDOWS)
PV_CAP = 240.0
BAT = Battery('C', 60.0, 300.0)
EPS = 1e-6
VMARGIN = 0.0005  # internal target 0.9505--1.0495, not new acceptance criteria
LMARGIN = 0.5  # internal target 99.5 percent
MAX_ITER = 6
FD_KW = 1.0
# Illustrative objective weights, NOT electricity tariffs or monetary savings.
W_IMPORT = 1.0
W_EXPORT = 0.25
W_PEAK = 3.0
W_CYCLE = 0.02
METRICS = [
    'v_A_pu',
    'v_B_pu',
    'v_C_pu',
    'v_LV_pu',
    'cable_1_pct',
    'cable_2_pct',
    'cable_3_pct',
    'trafo_pct',
    'grid_kw',
]
SCALE = np.array([100.0] * 4 + [1.0] * 5)
LOW = np.array([100 * (V_MIN + VMARGIN)] * 4 + [-np.inf] * 5)
HIGH = np.array([100 * (V_MAX - VMARGIN)] * 4 + [LOADING_MAX - LMARGIN] * 4 + [np.inf])


@dataclass
class Schedule:
    ev: np.ndarray  # bus, cohort, hour
    hp: np.ndarray  # bus, hour
    c: np.ndarray  # AC charging kW
    d: np.ndarray  # AC discharging kW
    active: bool = True

    @property
    def extra(self):
        return self.ev.sum(axis=1) + self.hp

    @property
    def net(self):
        p = self.extra.copy()
        p[2] += self.c - self.d
        return p

    @property
    def energy(self):
        return np.r_[
            BAT.energy_kwh * SOC_INITIAL,
            BAT.energy_kwh * SOC_INITIAL + np.cumsum((ETA_C * self.c - self.d / ETA_D) * DT_H),
        ]

    @property
    def temp(self):
        return np.array([thermal_trajectory(p) for p in self.hp])


def verify_schedule(s):
    assert s.ev.shape == (B, K, N) and s.hp.shape == (B, N) and s.c.shape == s.d.shape == (N,)
    assert np.isfinite(np.r_[s.ev.ravel(), s.hp.ravel(), s.c, s.d]).all()
    assert min(s.ev.min(), s.hp.min(), s.c.min(), s.d.min()) >= -EPS
    assert max(s.c.max(), s.d.max()) <= BAT.power_kw + EPS
    assert not ((s.c > EPS) & (s.d > EPS)).any()
    assert np.max(np.abs(np.delete(s.c, CHARGE_HOURS))) <= EPS
    assert np.max(np.abs(np.delete(s.d, DISCHARGE_HOURS))) <= EPS
    e = s.energy
    assert e.min() >= BAT.energy_kwh * SOC_MIN - EPS and e.max() <= BAT.energy_kwh * SOC_MAX + EPS
    check_close(e[-1], e[0], 'Cyclic battery energy', EPS)
    if not s.active:
        assert np.max(np.abs(s.net)) <= EPS
        return
    for j, (a, z) in enumerate(EV_WINDOWS.values()):
        p = s.ev[:, j, :]
        assert p.max() <= EV_PER_COHORT * EV_CHARGER_KW + EPS
        assert np.max(np.abs(np.c_[p[:, :a], p[:, z:]])) <= EPS
        states = EV_PER_COHORT * EV_ARRIVAL_KWH + EV_EFF * np.cumsum(p * DT_H, axis=1)
        assert states.max() <= EV_PER_COHORT * EV_CAP_KWH + EPS
        assert np.allclose(states[:, -1], EV_PER_COHORT * EV_TARGET_KWH, rtol=0, atol=EPS)
    assert s.hp.max() <= HP_MAX_KW + EPS
    t = s.temp
    assert t.min() >= 20 - EPS and t.max() <= 22 + EPS
    assert np.allclose(t[:, [0, -1]], T_INITIAL, rtol=0, atol=EPS)
    # Independently integrate the RC heat leakage across each interval.
    eq = OUTDOOR + COP * s.hp / UA
    mean = eq + (t[:, :-1] - eq) * (1 - A_TH) / (UA * DT_H / C_TH)
    leakage = UA * (mean - OUTDOOR) * DT_H
    assert np.allclose(COP * s.hp * DT_H - leakage, C_TH * np.diff(t, axis=1), rtol=0, atol=EPS)


def existing_schedule(profiles, flexible):
    _, detail = ev_schedule(profiles, float(flexible), 'reference')
    ev = np.zeros((B, K, N))
    for i, b in enumerate(BUS_NAMES):
        for j, k in enumerate(EV_WINDOWS):
            g = detail[(detail.bus == b) & (detail.cohort == k)].groupby('hour').charge_kw.sum()
            ev[i, j, g.index.to_numpy(dtype=int)] = g.to_numpy()
    hp, _ = heat_schedule(
        profiles,
        'flex' if flexible else 'fixed',
        20 if flexible else 21,
        22 if flexible else 21,
        'reference',
    )
    battery = make_schedule(profiles, BAT if flexible else None)
    return Schedule(
        ev,
        hp[list(BUS_NAMES)].to_numpy().T,
        battery.charge_kw.to_numpy(),
        battery.discharge_kw.to_numpy(),
    )


def solve_hour(pt, extra, storage, soc):
    """Explicit physical load/storage elements; +storage means charging."""
    pv = PV_CAP * pt.pv_factor
    net, buses = build_network({'C': pv}, pt.load_factor)
    ids = []
    for i, b in enumerate(BUS_NAMES):
        if extra[i] < -EPS:
            raise ValueError('Negative flexible load')
        ids.append(
            pp.create_load(
                net,
                bus=buses[b],
                p_mw=max(0.0, extra[i]) / 1000,
                q_mvar=0.0,
                name='Flexible load ' + b,
            )
        )
    sid = pp.create_storage(
        net,
        bus=buses['C'],
        p_mw=storage / 1000,
        q_mvar=0.0,
        max_e_mwh=BAT.energy_kwh / 1000,
        min_e_mwh=BAT.energy_kwh * SOC_MIN / 1000,
        sn_mva=BAT.power_kw / 1000,
        soc_percent=soc,
        name='Battery C',
    )
    pp.runpp(net, algorithm='nr', numba=False)
    if not net.converged:
        raise RuntimeError('AC power flow failed')
    for table, count in dict(
        bus=5, ext_grid=1, trafo=1, line=3, load=6, sgen=int(pv > 0), storage=1
    ).items():
        assert len(net[table]) == count, table
    for table, cols in dict(
        res_bus=['vm_pu', 'va_degree'],
        res_line=['pl_mw', 'ql_mvar', 'loading_percent'],
        res_trafo=['pl_mw', 'ql_mvar', 'loading_percent'],
        res_ext_grid=['p_mw', 'q_mvar'],
        res_load=['p_mw', 'q_mvar'],
        res_sgen=['p_mw', 'q_mvar'],
        res_storage=['p_mw', 'q_mvar'],
    ).items():
        assert np.isfinite(net[table][cols].to_numpy(dtype=float)).all(), table
    for i, idx in enumerate(ids):
        check_close(net.res_load.at[idx, 'p_mw'], extra[i] / 1000, 'Flexible load P', TOL)
    check_close(net.res_storage.at[sid, 'p_mw'], storage / 1000, 'Storage P', TOL)
    pg, qg = net.res_ext_grid[['p_mw', 'q_mvar']].sum() * 1000
    pl, ql = net.res_load[['p_mw', 'q_mvar']].sum() * 1000
    ps, qs = net.res_storage[['p_mw', 'q_mvar']].sum() * 1000
    pv_actual, qv = net.res_sgen[['p_mw', 'q_mvar']].sum() * 1000
    loss = (net.res_line.pl_mw.sum() + net.res_trafo.pl_mw.sum()) * 1000
    qnet = (net.res_line.ql_mvar.sum() + net.res_trafo.ql_mvar.sum()) * 1000
    pe = pg + pv_actual - pl - ps - loss
    qe = qg + qv - ql - qs - qnet
    base = 3 * P_LOAD_KW * pt.load_factor
    for a, b, l in [
        (pl, base + sum(extra), 'Demand'),
        (ql, base * np.tan(np.arccos(POWER_FACTOR)), 'Demand Q'),
        (pv_actual, pv, 'PV'),
        (qv, 0, 'PV Q'),
        (qs, 0, 'Storage Q'),
        (pe, 0, 'P balance'),
        (qe, 0, 'Q balance'),
    ]:
        check_close(a, b, l, TOL * 1000)
    v = net.res_bus.vm_pu
    line = net.res_line.loading_percent
    tr = net.res_trafo.loading_percent.max()
    u, o, lo, to = (
        bool(v.min() < V_MIN),
        bool(v.max() > V_MAX),
        bool(line.max() > LOADING_MAX),
        bool(tr > LOADING_MAX),
    )
    row = dict(
        hour=pt.hour,
        base_kw=base,
        pv_kw=pv_actual,
        added_kw=sum(extra),
        demand_kw=pl,
        storage_kw=ps,
        grid_kw=pg,
        grid_kvar=qg,
        import_kw=max(pg, 0),
        export_kw=max(-pg, 0),
        loss_kw=loss,
        min_vm_pu=v.min(),
        max_vm_pu=v.max(),
        max_line_pct=line.max(),
        trafo_pct=tr,
        undervoltage=u,
        overvoltage=o,
        line_overload=lo,
        trafo_overload=to,
        feasible=not (u or o or lo or to),
        p_error_kw=pe,
        q_error_kvar=qe,
        v_LV_pu=v.loc[net.trafo.lv_bus.iloc[0]],
    )
    for b, idx in buses.items():
        row['v_' + b + '_pu'] = v.loc[idx]
    for j, x in enumerate(line, 1):
        row[f'cable_{j}_pct'] = x
    return row


def evaluate(profiles, s, label):
    verify_schedule(s)
    e = s.energy
    t = s.temp if s.active else np.full((B, N + 1), np.nan)
    rows = []
    for pt in profiles.itertuples(index=False):
        h = pt.hour
        r = solve_hour(pt, s.extra[:, h], s.c[h] - s.d[h], 100 * e[h] / BAT.energy_kwh)
        r.update(
            scenario=label,
            charge_kw=s.c[h],
            discharge_kw=s.d[h],
            battery_energy_start_kwh=e[h],
            battery_energy_end_kwh=e[h + 1],
            soc_start_pct=100 * e[h] / BAT.energy_kwh,
            soc_end_pct=100 * e[h + 1] / BAT.energy_kwh,
            ev_kw=s.ev[:, :, h].sum(),
            hp_kw=s.hp[:, h].sum(),
            battery_loss_kw=(1 - ETA_C) * s.c[h] + (1 / ETA_D - 1) * s.d[h],
        )
        for i, b in enumerate(BUS_NAMES):
            r.update(
                {
                    f'ev_{b}_kw': s.ev[i, :, h].sum(),
                    f'hp_{b}_kw': s.hp[i, h],
                    f't_{b}_start_c': t[i, h],
                    f't_{b}_end_c': t[i, h + 1],
                }
            )
        rows.append(r)
    return pd.DataFrame(rows)


class LP:
    """Allocate named blocks, collect dense rows (small teaching model)."""

    def __init__(self):
        self.bounds = []
        self.eq = []
        self.be = []
        self.ub = []
        self.bu = []

    def block(self, shape, lo=0.0, hi=None):
        n = int(np.prod(shape))
        start = len(self.bounds)
        self.bounds.extend([(lo, hi)] * n)
        return np.arange(start, start + n).reshape(shape)

    def row(self):
        return np.zeros(len(self.bounds))

    def bound(self, i, lo, hi):
        self.bounds[int(i)] = (lo, hi)

    def equal(self, r, v):
        self.eq.append(r)
        self.be.append(v)

    def upper(self, r, v):
        self.ub.append(r)
        self.bu.append(v)


def optimise(profiles, anchor, actual, network, trust=70.0):
    """LP with local grid and network sensitivities at each hourly AC point."""
    lp = LP()
    ev = lp.block((B, K, N), 0, EV_PER_COHORT * EV_CHARGER_KW)
    hp = lp.block((B, N), 0, HP_MAX_KW)
    temp = lp.block((B, N + 1), 20, 22)
    c = lp.block((N,), 0, BAT.power_kw)
    d = lp.block((N,), 0, BAT.power_kw)
    e = lp.block((N + 1,), SOC_MIN * BAT.energy_kwh, SOC_MAX * BAT.energy_kwh)
    imp = lp.block((N,))
    exp = lp.block((N,))
    peak = int(lp.block((1,))[0])
    slack = int(lp.block((1,), 0, None if network else 0)[0])
    for i in range(B):
        for j, (a, z) in enumerate(EV_WINDOWS.values()):
            r = lp.row()
            r[ev[i, j, :]] = EV_EFF * DT_H
            lp.equal(r, EV_PER_COHORT * (EV_TARGET_KWH - EV_ARRIVAL_KWH))
            for h in range(N):
                if not a <= h < z:
                    lp.bound(ev[i, j, h], 0, 0)
        lp.bound(temp[i, 0], T_INITIAL, T_INITIAL)
        lp.bound(temp[i, -1], T_INITIAL, T_INITIAL)
        for h in range(N):
            r = lp.row()
            r[temp[i, h + 1]] = 1
            r[temp[i, h]] = -A_TH
            r[hp[i, h]] = -B_TH * COP[h]
            lp.equal(r, (1 - A_TH) * OUTDOOR[h])
    lp.bound(e[0], SOC_INITIAL * BAT.energy_kwh, SOC_INITIAL * BAT.energy_kwh)
    lp.bound(e[-1], SOC_INITIAL * BAT.energy_kwh, SOC_INITIAL * BAT.energy_kwh)
    for h in range(N):
        if h not in CHARGE_HOURS:
            lp.bound(c[h], 0, 0)
        if h not in DISCHARGE_HOURS:
            lp.bound(d[h], 0, 0)
        r = lp.row()
        r[e[h + 1]] = 1
        r[e[h]] = -1
        r[c[h]] = -ETA_C * DT_H
        r[d[h]] = DT_H / ETA_D
        lp.equal(r, 0)
    for pt in profiles.itertuples(index=False):
        h = pt.hour
        rows = []
        for i in range(B):
            r = lp.row()
            r[ev[i, :, h]] = 1
            r[hp[i, h]] = 1
            if i == 2:
                r[c[h]] = 1
                r[d[h]] = -1
            rows.append(r)
            lp.upper(r, anchor.net[i, h] + trust)
            lp.upper(-r, -anchor.net[i, h] + trust)
        M = np.array(rows)
        y = actual.loc[h, METRICS].to_numpy(dtype=float) * SCALE
        J = np.empty((len(METRICS), B))
        for i in range(B):
            x = anchor.extra[:, h].copy()
            x[i] += FD_KW
            pert = solve_hour(
                pt, x, anchor.c[h] - anchor.d[h], 100 * anchor.energy[h] / BAT.energy_kwh
            )
            J[:, i] = (np.array([pert[k] for k in METRICS]) * SCALE - y) / FD_KW
        # y(x)=offset+J*x. Grid import/export split uses the same local AC model.
        offset = y - J @ anchor.net[:, h]
        coef = J @ M
        r = coef[-1].copy()
        r[imp[h]] = -1
        r[exp[h]] = 1
        lp.equal(r, -offset[-1])
        r = lp.row()
        r[imp[h]] = 1
        r[peak] = -1
        lp.upper(r, 0)
        if network:
            for j in range(len(METRICS) - 1):
                if np.isfinite(HIGH[j]):
                    r = coef[j].copy()
                    r[slack] = -1
                    lp.upper(r, HIGH[j] - offset[j])
                if np.isfinite(LOW[j]):
                    r = -coef[j].copy()
                    r[slack] = -1
                    lp.upper(r, offset[j] - LOW[j])
    cost = lp.row()
    cost[imp] = W_IMPORT * DT_H
    cost[exp] = W_EXPORT * DT_H
    cost[peak] = W_PEAK
    cost[c] = W_CYCLE * DT_H
    cost[d] = W_CYCLE * DT_H

    # Lexicographic phase 1: minimise common network slack, measured in percentage points.
    # Phase 2: minimise the illustrative grid objective with that slack fixed to tolerance.
    def run(obj):
        opt = linprog(
            obj,
            A_eq=np.array(lp.eq),
            b_eq=lp.be,
            A_ub=np.array(lp.ub),
            b_ub=lp.bu,
            bounds=lp.bounds,
            method='highs',
        )
        if not opt.success:
            raise RuntimeError('LP failed: ' + opt.message)
        return opt

    if network:
        first = lp.row()
        first[slack] = 1
        opt = run(first)
        lp.bound(slack, 0, max(0, opt.x[slack]) + 1e-7)
    opt = run(cost)
    x = opt.x
    s = Schedule(
        np.maximum(x[ev], 0), np.maximum(x[hp], 0), np.maximum(x[c], 0), np.maximum(x[d], 0)
    )
    verify_schedule(s)
    assert np.allclose(s.energy, x[e], rtol=0, atol=EPS)
    assert np.allclose(s.temp, x[temp], rtol=0, atol=EPS)
    return s, float(x[slack]), float(opt.fun)


def actual_score(g):
    return (
        W_IMPORT * g.import_kw.sum() * DT_H
        + W_EXPORT * g.export_kw.sum() * DT_H
        + W_PEAK * g.import_kw.max()
        + W_CYCLE * (g.charge_kw + g.discharge_kw).sum() * DT_H
    )


def severity(g, margin=False):
    lo = V_MIN + (VMARGIN if margin else 0)
    hi = V_MAX - (VMARGIN if margin else 0)
    lim = LOADING_MAX - (LMARGIN if margin else 0)
    return max(
        0.0,
        100 * (lo - g.min_vm_pu.min()),
        100 * (g.max_vm_pu.max() - hi),
        g.max_line_pct.max() - lim,
        g.trafo_pct.max() - lim,
    )


def iterate(profiles, initial, initial_df, network, label):
    anchor = initial
    actual = initial_df
    history = []
    best = None
    for k in range(MAX_ITER):
        s, slack, obj = optimise(profiles, anchor, actual, network, trust=70.0 if k < 2 else 35.0)
        g = evaluate(profiles, s, label)
        v = severity(g)
        m = severity(g, True)
        score = actual_score(g)
        key = (int((~g.feasible).any()), v, score) if network else (score,)
        history.append(
            dict(
                scenario=label,
                iteration=k + 1,
                linear_slack_pct_points=slack,
                linear_objective=obj,
                ac_objective=score,
                violation_hours=int((~g.feasible).sum()),
                ac_severity_pct_points=v,
                margin_excess_pct_points=m,
            )
        )
        print(
            f'{label}: iteration {k+1}, LP slack {slack:.6f}, AC violation hours {(~g.feasible).sum()}, objective {score:.3f}',
            flush=True,
        )
        if best is None or key < best[0]:
            best = (key, s, g)
        change = np.max(np.abs(s.net - anchor.net))
        anchor, actual = s, g
        if change < 0.05:
            break
        if network and m < 1e-6 and k >= 2:
            break
    return best[1], best[2], history


def summarise(g, s):
    E = lambda col: g[col].sum() * DT_H
    delta = s.energy[-1] - s.energy[0]
    err = (
        E('import_kw')
        + E('pv_kw')
        - E('export_kw')
        - E('base_kw')
        - E('ev_kw')
        - E('hp_kw')
        - E('loss_kw')
        - E('battery_loss_kw')
        - delta
    )
    check_close(err, 0, 'Whole-system daily energy', N * TOL * 1000 * DT_H)
    check_close(E('base_kw'), 2112, 'Base demand', EPS)
    check_close(E('pv_kw'), 1483.2, 'PV', EPS)
    return dict(
        scenario=g.scenario.iloc[0],
        base_kwh=E('base_kw'),
        pv_kwh=E('pv_kw'),
        ev_ac_kwh=E('ev_kw'),
        ev_battery_gain_kwh=E('ev_kw') * EV_EFF,
        hp_ac_kwh=E('hp_kw'),
        charge_kwh=E('charge_kw'),
        discharge_kwh=E('discharge_kw'),
        import_kwh=E('import_kw'),
        export_kwh=E('export_kw'),
        network_loss_kwh=E('loss_kw'),
        battery_loss_kwh=E('battery_loss_kw'),
        network_plus_battery_loss_kwh=E('loss_kw') + E('battery_loss_kw'),
        ev_loss_kwh=E('ev_kw') * (1 - EV_EFF),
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
        min_soc_pct=100 * s.energy.min() / BAT.energy_kwh,
        max_soc_pct=100 * s.energy.max() / BAT.energy_kwh,
        min_indoor_c=s.temp.min() if s.active else np.nan,
        max_indoor_c=s.temp.max() if s.active else np.nan,
        final_soc_pct=100 * s.energy[-1] / BAT.energy_kwh,
        final_indoor_c=s.temp[:, -1].mean() if s.active else np.nan,
        ac_objective=actual_score(g),
        energy_error_kwh=err,
    )


def details(s, label):
    rows = []
    for i, b in enumerate(BUS_NAMES):
        for j, (k, (a, z)) in enumerate(EV_WINDOWS.items()):
            e = EV_PER_COHORT * EV_ARRIVAL_KWH
            for h in range(a, z):
                p = s.ev[i, j, h]
                end = e + EV_EFF * p * DT_H
                rows.append(
                    dict(
                        scenario=label,
                        bus=b,
                        cohort=k,
                        hour=h,
                        charge_kw=p,
                        energy_start_kwh=e,
                        energy_end_kwh=end,
                        departure=z,
                    )
                )
                e = end
    return rows


def plots(df):
    fig, ax = plt.subplots(2, 2, figsize=(12, 8), layout='constrained')
    for label, g in df.groupby('scenario', sort=False):
        for a, key in zip(ax.flat, ['grid_kw', 'min_vm_pu', 'max_vm_pu', 'max_line_pct']):
            a.plot(g.hour, g[key], label=label, marker='.', ms=3)
    for a, y in zip(
        ax.flat,
        [
            'Grid P (kW; export < 0)',
            'Minimum voltage (pu)',
            'Maximum voltage (pu)',
            'Maximum cable loading (%)',
        ],
    ):
        a.set(xlabel='Hour', ylabel=y)
        a.grid(alpha=0.25)
    for a, v in [(ax[0, 1], V_MIN), (ax[1, 0], V_MAX), (ax[1, 1], 100)]:
        a.axhline(v, color='black', ls='--', lw=1)
    ax[0, 0].legend(fontsize=8)
    fig.savefig(OUT / 'network_results.png', dpi=160)
    plt.close(fig)
    g = df[df.scenario == 'Network-aware coordinated']
    fig, ax = plt.subplots(3, 1, figsize=(11, 9), layout='constrained')
    for col in ['ev_kw', 'hp_kw', 'charge_kw']:
        ax[0].step(g.hour, g[col], where='post', label=col)
    ax[0].step(g.hour, -g.discharge_kw, where='post', label='Battery discharge (negative)')
    ax[0].set_ylabel('AC power (kW)')
    ax[0].legend()
    ax[1].plot(range(25), np.r_[g.soc_start_pct, g.soc_end_pct.iloc[-1]])
    ax[1].axhline(20, ls='--')
    ax[1].axhline(90, ls='--')
    ax[1].set_ylabel('Battery SOC (%)')
    for b in BUS_NAMES:
        ax[2].plot(range(25), np.r_[g[f't_{b}_start_c'], g[f't_{b}_end_c'].iloc[-1]], label=b)
    ax[2].axhline(20, ls='--')
    ax[2].axhline(22, ls='--')
    ax[2].set_ylabel('Indoor temperature (C)')
    ax[2].legend()
    for a in ax:
        a.set_xlabel('Hour / hour boundary')
        a.grid(alpha=0.25)
    fig.savefig(OUT / 'coordinated_schedule.png', dpi=160)
    plt.close(fig)


def report(summary):
    cols = [
        'scenario',
        'peak_import_kw',
        'min_vm_pu',
        'max_vm_pu',
        'max_line_pct',
        'violation_h',
        'import_kwh',
        'export_kwh',
        'network_plus_battery_loss_kwh',
        'ac_objective',
    ]
    table = summary[cols]
    lines = ['| ' + ' | '.join(cols) + ' |', '| ' + ' | '.join(['---'] * len(cols)) + ' |']
    for row in table.itertuples(index=False, name=None):
        lines.append(
            '| ' + ' | '.join(f'{v:.4f}' if isinstance(v, float) else str(v) for v in row) + ' |'
        )
    final = summary.iloc[-1]
    status = (
        'AC feasible at all sampled hours'
        if final.violation_h == 0
        else f'AC violations remain at {final.violation_h} hours; not a feasible solution'
    )
    independent = summary[summary.scenario == 'Independent flexibility'].iloc[0]
    free = summary[summary.scenario == 'Joint without network limits'].iloc[0]
    if free.violation_h == 0:
        comparison = 'The joint schedule without explicit network limits was also AC feasible. No additional feasibility benefit from explicit limits is demonstrated for this day.'
    else:
        comparison = f'The joint schedule without explicit limits had {free.violation_h} violation hours, compared with {final.violation_h} for the network-aware schedule.'
    comparison += f' Independent flexibility had {independent.violation_h} violation hours; the network-aware result had {final.violation_h}. '
    doc = ROOT / 'docs' / 'experiment_008_coordinated_der.md'
    doc.parent.mkdir(parents=True, exist_ok=True)
    doc.write_text(
        '# Experiment 008 — Coordinated DER scheduling\n\n' + status + '\n\n## Method\n'
        'Reuse the synthetic five-bus feeder, 240 kW PV at C, 24 EVs, three RC building groups and a 60 kW / 300 kWh battery at C. '
        'Compare no added devices, immediate EV/fixed heating with idle storage, independently scheduled resources, joint scheduling without network constraints, and joint network-aware scheduling. '
        'The battery uses the same exclusive charge/discharge windows as Experiment 005; EV availability and departure energy, 20–22 C thermal comfort, cyclic temperature and battery SOC are enforced. '
        'Hourly AC finite differences approximate grid P, four LV voltages, three cable loadings and transformer loading as functions of three nodal active power changes. '
        'The network-aware LP first minimises common constraint slack, then the illustrative objective import + 0.25 export + 3 peak import + 0.02 battery throughput. '
        'This is a synthetic weighting, not a tariff. Local trust regions and repeated AC checks are used. Internal targets are 0.9505–1.0495 pu and 99.5% loading; actual feasibility uses 0.95–1.05 pu and 100%. '
        'PV is not curtailed. All flexible devices operate at unity power factor.\n\n## Actual AC results\n'
        + '\n'.join(lines)
        + '\n\n'
        '## Interpretation and limits\n'
        + comparison
        + '\n\nThe no-device case is contextual, not an equal-service comparator. The fixed-temperature case supplies a different thermal comfort trajectory; all flexible cases share identical admissible comfort limits and EV service. '
        'The LP does not establish global AC optimality; nonzero violations must be reported, and sampled feasibility does not imply robustness to forecast errors. '
        'Synthetic data, fixed battery windows and a balanced steady-state network limit external validity. No real tariffs, degradation, inverter reactive control or sub-hour dynamics are modelled. '
        'The independently scheduled case is the principal comparator. See iteration_history.csv for predicted slack and actual AC violations.\n\n'
        '![Network results](../results/experiment_008/network_results.png)\n\n![Schedule](../results/experiment_008/coordinated_schedule.png)\n',
        encoding='utf-8',
    )


def main():
    print('--- EXPERIMENT 008: COORDINATED DER OPTIMISATION ---', flush=True)
    p = build_profiles()
    regression_check()
    zero = Schedule(np.zeros((B, K, N)), np.zeros((B, N)), np.zeros(N), np.zeros(N), False)
    base = evaluate(p, zero, 'No added devices')
    verify_reference(base)
    print('Experiment 002 and 004 reference checks passed.', flush=True)
    fixed = existing_schedule(p, False)
    ind = existing_schedule(p, True)
    # Reproduce the device service/energy totals already validated in 005--007.
    for sc, heat in [(fixed, 564.703), (ind, 541.141)]:
        check_close(sc.ev.sum() * DT_H * EV_EFF, 288.0, 'Published EV service', EPS)
        check_close(sc.hp.sum() * DT_H, heat, 'Published heat electricity', 0.002)
    check_close(ind.c.sum() * DT_H, 180.0, 'Published battery charge', EPS)
    check_close(ind.d.sum() * DT_H, 162.45, 'Published battery discharge', EPS)
    print('Experiment 005--007 schedule reference checks passed.', flush=True)
    g_fixed = evaluate(p, fixed, 'Uncontrolled devices')
    g_ind = evaluate(p, ind, 'Independent flexibility')
    free, g_free, h_free = iterate(p, ind, g_ind, False, 'Joint without network limits')
    joint, g_joint, h_joint = iterate(p, ind, g_ind, True, 'Network-aware coordinated')
    cases = [(zero, base), (fixed, g_fixed), (ind, g_ind), (free, g_free), (joint, g_joint)]
    df = pd.concat([g for _, g in cases], ignore_index=True)
    s = pd.DataFrame([summarise(g, x) for x, g in cases])
    assert len(df) == 120 and not df.duplicated(['scenario', 'hour']).any()
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / 'hourly_results.csv', index=False)
    s.to_csv(OUT / 'daily_summary.csv', index=False)
    df[~df.feasible].to_csv(OUT / 'violations.csv', index=False)
    pd.DataFrame(h_free + h_joint).to_csv(OUT / 'iteration_history.csv', index=False)
    pd.DataFrame([r for x, g in cases if x.active for r in details(x, g.scenario.iloc[0])]).to_csv(
        OUT / 'ev_cohort_schedule.csv', index=False
    )
    plots(df)
    report(s)
    print(
        '\n--- DAILY ENERGY (kWh) ---\n'
        + s[
            [
                'scenario',
                'ev_ac_kwh',
                'hp_ac_kwh',
                'charge_kwh',
                'discharge_kwh',
                'import_kwh',
                'export_kwh',
                'network_loss_kwh',
                'battery_loss_kwh',
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(
        '\n--- AC LIMITS AND OBJECTIVE ---\n'
        + s[
            [
                'scenario',
                'peak_import_kw',
                'min_vm_pu',
                'max_vm_pu',
                'max_line_pct',
                'max_trafo_pct',
                'violation_h',
                'ac_objective',
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    print(
        '\n--- DEVICE SERVICE ---\n'
        + s[
            [
                'scenario',
                'ev_battery_gain_kwh',
                'min_soc_pct',
                'max_soc_pct',
                'final_soc_pct',
                'min_indoor_c',
                'max_indoor_c',
                'final_indoor_c',
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    print(f'Validated {len(df)} final hourly records, plus sensitivity/iteration solves.')
    print(
        f'Max hourly P residual: {df.p_error_kw.abs().max():.9f} kW; Q: {df.q_error_kvar.abs().max():.9f} kvar'
    )
    print(f'Max daily energy residual: {s.energy_error_kwh.abs().max():.9f} kWh')
    if g_free.feasible.all():
        print(
            'Note: joint scheduling without explicit network constraints is also AC feasible on this day.'
        )
    print(
        'NETWORK-AWARE RESULT:',
        (
            'AC FEASIBLE'
            if g_joint.feasible.all()
            else 'AC VIOLATIONS REMAIN (inspect violations.csv; not a feasible solution)'
        ),
    )
    print('Outputs:', OUT)


if __name__ == '__main__':
    main()
