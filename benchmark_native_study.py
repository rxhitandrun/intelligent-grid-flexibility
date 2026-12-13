"""Experiments 009/010: native SimBench and measurement-derived profile transfer.
No external downloads. Run native baseline first; --der enables a pilot DER study.
Experiment 010 requires a validated CSV from empirical_profile_ingest.py.
All AC outputs are produced by local pandapower runs, not supplied estimates.
"""

from pathlib import Path
import argparse, hashlib, json, platform, sys
from importlib.metadata import version
import numpy as np
import pandas as pd
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent
CODE = '1-LV-rural1--0-sw'
DT = 0.25
N = 24
VMIN, VMAX, LMAX = 0.95, 1.05, 100.0
ETA, EVE = 0.95, 0.95
WINDOWS = [(9, 16), (17, 24)]
# One quarter of Experiment 008 device penetration; pilot assumption, not measured.
BP, BE = 15.0, 75.0
UA, CTH, HP = 0.375, 3.0, 3.0
A = np.exp(-UA / CTH)
OUTDOOR = np.array(
    [5, 5, 4, 4, 4, 4, 5, 5, 6, 7, 8, 9, 10, 10, 10, 9, 8, 7, 6, 5, 5, 5, 5, 5], float
)
EPS = 1e-5


def require(ok, message):
    if not ok:
        raise ValueError(message)


def native_profiles(net, sb, day):
    raw = sb.get_absolute_values(net, profiles_instead_of_study_cases=True)
    tables = {}
    for key, frame in raw.items():
        e, c = key.split('.') if isinstance(key, str) else key
        if len(frame.columns) == 0:
            continue
        require(frame.columns.isin(net[e].index).all(), f'Unknown {e} profile IDs')
        d = frame.iloc[day * 96 : (day + 1) * 96].reset_index(drop=True).copy()
        require(
            len(d) == 96 and np.isfinite(d.to_numpy(dtype=float)).all(),
            f'Incomplete native {key} day',
        )
        tables[e, c] = d
    for key in [('load', 'p_mw'), ('load', 'q_mvar'), ('sgen', 'p_mw')]:
        require(key in tables, f'Expected profile {key} missing; inspect SimBench schema')
    # All profile values are absolute MW/Mvar; element scaling remains native.
    times = net.profiles['load']['time'].iloc[day * 96 : (day + 1) * 96].astype(str).tolist()
    require(len(times) == 96, 'Incomplete timestamps')
    ts = pd.to_datetime(times, dayfirst=True, format='mixed', errors='raise')
    require(
        ((ts[1:] - ts[:-1]) == pd.Timedelta(minutes=15)).all()
        and ts[0].hour == 0
        and ts[0].minute == 0,
        'Selected native day is not a regular midnight-to-midnight day',
    )
    return tables, times


def empirical_transfer(net, tables, path):
    """Shape transfer, not reconstruction of actual German feeder measurements.
    Match each replaced element's native daily energy, keep other profiles intact.
    """
    df = pd.read_csv(path)
    cols = ['timestamp_utc', 'load_kw', 'pv_kw', 'temperature_c']
    require(set(cols) <= set(df), 'Missing empirical CSV columns')
    ts = pd.to_datetime(df.timestamp_utc, utc=True, errors='raise')
    require(
        len(df) == 96 and (ts.diff().iloc[1:] == pd.Timedelta(minutes=15)).all(),
        'Expected 96 consecutive quarters',
    )
    local = ts.dt.tz_convert('Europe/Zurich')
    require(
        local.dt.hour.iloc[0] == 0
        and local.dt.minute.iloc[0] == 0
        and local.dt.date.nunique() == 1,
        'Expected one complete Swiss local day',
    )
    require(np.isfinite(df[cols[1:]].to_numpy(float)).all(), 'Nonfinite empirical data')
    require(
        (df[['load_kw', 'pv_kw']] >= 0).all().all() and df.load_kw.sum() > 0 and df.pv_kw.sum() > 0,
        'Invalid empirical power/zero-energy day',
    )
    meta = path.with_suffix('.json')
    require(meta.is_file(), 'Missing provenance JSON from ingestion')
    provenance = json.loads(meta.read_text())
    require(
        provenance.get('output_sha256') == hashlib.sha256(path.read_bytes()).hexdigest(),
        'CSV hash mismatch',
    )
    p = tables['load', 'p_mw']
    q = tables['load', 'q_mvar']
    g = tables['sgen', 'p_mw']
    homes = net.load.index[
        net.load.profile.astype(str).str.upper().str.startswith('H0') & net.load.in_service
    ]
    pv = net.sgen.index[
        net.sgen.profile.astype(str).str.upper().str.startswith('PV') & net.sgen.in_service
    ]
    # Type names vary by SimBench conversion; use explicit PV labels only.
    if len(pv) == 0 and 'type' in net.sgen:
        pv = net.sgen.index[
            net.sgen.type.astype(str).str.lower().isin(['pv', 'solar', 'photovoltaic'])
            & net.sgen.in_service
        ]
    require(
        len(homes) > 0 and len(pv) > 0,
        'Cannot identify H0 residential loads / PV; inspect element inventory',
    )
    for idx in homes:
        require(idx in p and idx in q, 'Missing native H0 P/Q profile')
        p0, q0 = p[idx].sum(), q[idx].sum()
        p[idx] = df.load_kw.to_numpy() / df.load_kw.sum() * p0
        q[idx] = df.load_kw.to_numpy() / df.load_kw.sum() * q0
        require(
            np.allclose([p[idx].sum(), q[idx].sum()], [p0, q0], rtol=0, atol=1e-9),
            'Load energy matching failed',
        )
    for idx in pv:
        require(idx in g, 'Missing native PV profile')
        g0 = g[idx].sum()
        g[idx] = df.pv_kw.to_numpy() / df.pv_kw.sum() * g0
        require(np.isclose(g[idx].sum(), g0, rtol=0, atol=1e-9), 'PV energy matching failed')
        # Do not silently exceed an available finite nameplate.
        rating = net.sgen.at[idx, 'sn_mva'] if 'sn_mva' in net.sgen else np.nan
        if np.isfinite(rating) and rating > 0:
            require(
                g[idx].max() * net.sgen.at[idx, 'scaling'] <= rating + 1e-8,
                f'PV {idx} exceeds nameplate under energy matching',
            )
    provenance.update(
        replaced_load_ids=homes.tolist(),
        replaced_pv_ids=pv.tolist(),
        mapping='Per-element native daily P and Q energy matched to one measured household shape; synchronised shape, no diversity claim',
    )
    return (
        df.temperature_c.to_numpy().reshape(24, 4).mean(axis=1),
        ts.astype(str).tolist(),
        provenance,
    )


class Grid:
    def __init__(self, net, pp, tables, buses=()):
        self.net, self.pp, self.tables = net, pp, tables
        self.buses = list(buses)
        self.added = [
            pp.create_load(net, b, 0.0, q_mvar=0.0, name=f'Pilot flexible demand {b}')
            for b in buses
        ]
        self.store = (
            pp.create_storage(
                net,
                buses[-1],
                0.0,
                max_e_mwh=BE / 1000,
                min_e_mwh=0.2 * BE / 1000,
                q_mvar=0.0,
                sn_mva=BP / 1000,
                soc_percent=20.0,
                name='Pilot battery',
            )
            if len(buses)
            else None
        )
        self.bus_ids = net.bus.index[net.bus.in_service]
        self.line_ids = net.line.index[net.line.in_service]
        self.trafo_ids = net.trafo.index[net.trafo.in_service]
        require(len(net.ext_grid.index[net.ext_grid.in_service]) == 1, 'Expected one slack source')
        self.lo = np.r_[
            100 * VMIN * np.ones(len(self.bus_ids)),
            np.full(len(self.line_ids) + len(self.trafo_ids) + 1, -np.inf),
        ]
        self.hi = np.r_[
            100 * VMAX * np.ones(len(self.bus_ids)),
            LMAX * np.ones(len(self.line_ids) + len(self.trafo_ids)),
            np.inf,
        ]
        self.names = (
            [f'bus_{x}_voltage_pct' for x in self.bus_ids]
            + [f'line_{x}_loading_pct' for x in self.line_ids]
            + [f'trafo_{x}_loading_pct' for x in self.trafo_ids]
            + ['grid_kw']
        )

    def solve(self, slot, x=None, storage=0.0, hourly=False):
        net = self.net
        for (e, c), f in self.tables.items():
            vals = f.iloc[4 * slot : 4 * slot + 4].mean() if hourly else f.iloc[slot]
            net[e].loc[f.columns, c] = vals.to_numpy()
        if x is not None:
            net.load.loc[self.added, 'p_mw'] = np.asarray(x) / 1000
            net.storage.at[self.store, 'p_mw'] = storage / 1000
        # DC initialisation accounts for native transformer phase shifts.
        # The final solution is still nonlinear AC Newton-Raphson.
        try:
            self.pp.runpp(
                net,
                algorithm='nr',
                calculate_voltage_angles=True,
                numba=False,
                init='dc',
                max_iteration=30,
                check_connectivity=True,
            )
        except self.pp.auxiliary.LoadflowNotConverged:
            print(f'AC convergence failure: slot={slot}, hourly={hourly}', flush=True)
            print(
                'Transformer phase shifts (degrees):', net.trafo.shift_degree.tolist(), flush=True
            )
            print('Transformer tap positions:', net.trafo.tap_pos.tolist(), flush=True)
            print(
                'In-service load MW:',
                (net.load.p_mw * net.load.scaling)[net.load.in_service].sum(),
                flush=True,
            )
            print(
                'In-service load Mvar:',
                (net.load.q_mvar * net.load.scaling)[net.load.in_service].sum(),
                flush=True,
            )
            print(
                'In-service generation MW:',
                (net.sgen.p_mw * net.sgen.scaling)[net.sgen.in_service].sum(),
                flush=True,
            )
            raise
        require(net.converged, 'AC did not converge')
        v = net.res_bus.loc[self.bus_ids, 'vm_pu'].to_numpy(float)
        line = net.res_line.loc[self.line_ids, 'loading_percent'].to_numpy(float)
        trafo = net.res_trafo.loc[self.trafo_ids, 'loading_percent'].to_numpy(float)
        grid = 1000 * net.res_ext_grid.p_mw.sum()
        y = np.r_[100 * v, line, trafo, grid]
        require(np.isfinite(y).all(), 'Nonfinite result / unsupplied bus')
        require(len(line) > 0 and len(trafo) > 0, 'Expected lines and transformers')
        # Bus sign convention: consumption positive; slack injection negative.
        loss_p = loss_q = 0.0
        for e in ['line', 'trafo', 'trafo3w', 'impedance']:
            r = net['res_' + e]
            if len(r):
                loss_p += r.pl_mw.sum()
                loss_q += r.ql_mvar.sum()
        busp = net.res_bus.loc[self.bus_ids, 'p_mw']
        busq = net.res_bus.loc[self.bus_ids, 'q_mvar']
        require(np.isfinite(busp).all() and np.isfinite(busq).all(), 'Nonfinite bus injection')
        pe = 1000 * (busp.sum() + loss_p)
        qe = 1000 * (busq.sum() + loss_q)
        require(abs(pe) < 0.01 and abs(qe) < 0.01, f'P/Q balance residual {pe}, {qe} kW/kvar')
        viol = max(0.0, np.max(self.lo - y), np.max(y - self.hi))
        r = dict(
            grid_kw=grid,
            import_kw=max(grid, 0),
            export_kw=max(-grid, 0),
            loss_kw=1000 * loss_p,
            min_vm_pu=v.min(),
            max_vm_pu=v.max(),
            max_line_pct=line.max(),
            max_trafo_pct=trafo.max(),
            p_error_kw=pe,
            q_error_kvar=qe,
            violation=viol > 1e-6,
            severity_pct_points=viol,
            native_load_kw=1000 * net.res_load.drop(index=self.added).p_mw.sum(),
            sgen_kw=1000 * net.res_sgen.p_mw.sum(),
        )
        return y, r


def states(ev, hp, ch, dis, tout):
    cop = np.clip(2.5 + 0.08 * (tout - 2), 2, 4)
    t = np.full((3, 25), 21.0)
    e = np.r_[0.2 * BE, 0.2 * BE + np.cumsum(ETA * ch - dis / ETA)]
    for h in range(24):
        t[:, h + 1] = A * t[:, h] + (1 - A) * (tout[h] + cop[h] * hp[:, h] / UA)
    require(
        np.isfinite(np.r_[ev.ravel(), hp.ravel(), ch, dis, e, t.ravel()]).all(),
        'Nonfinite schedule',
    )
    require(
        min(ev.min(), hp.min(), ch.min(), dis.min()) >= -EPS
        and ev.max() <= 7 + EPS
        and hp.max() <= HP + EPS,
        'Device power limits',
    )
    require(
        max(ch.max(), dis.max()) <= BP + EPS and not ((ch > EPS) & (dis > EPS)).any(),
        'Battery power/exclusivity',
    )
    require(
        np.max(np.abs(np.delete(ch, [11, 12, 13]))) < EPS
        and np.max(np.abs(np.delete(dis, [18, 19, 20]))) < EPS,
        'Battery windows',
    )
    require(
        e.min() >= 0.2 * BE - EPS and e.max() <= 0.9 * BE + EPS and abs(e[-1] - e[0]) < EPS,
        'SOC constraint',
    )
    for j, (a, b) in enumerate(WINDOWS):
        require(np.max(np.abs(np.c_[ev[:, j, :a], ev[:, j, b:]])) < EPS, 'EV availability')
        require(
            np.allclose(EVE * ev[:, j, :].sum(axis=1), 12.0, atol=EPS, rtol=0),
            'EV departure energy',
        )
    require(
        t.min() >= 20 - EPS and t.max() <= 22 + EPS and np.allclose(t[:, -1], 21, atol=EPS, rtol=0),
        'Thermal comfort/cyclic temperature',
    )
    # Exact RC interval-average temperature and thermal energy check.
    eq = tout + cop * hp / UA
    avg = eq + (t[:, :-1] - eq) * (1 - A) / (UA / CTH)
    require(
        np.allclose(cop * hp - UA * (avg - tout), CTH * np.diff(t), atol=EPS, rtol=0),
        'Thermal balance',
    )
    return e, t


def uncontrolled(tout):
    ev = np.zeros((3, 2, 24))
    hp = np.tile(UA * (21 - tout) / np.clip(2.5 + 0.08 * (tout - 2), 2, 4), (3, 1))
    require(
        hp.min() >= -EPS and hp.max() <= HP + EPS,
        'Fixed 21 C heating comparator is infeasible with assumed heat pump rating or requires cooling; do not silently change ratings or temperature',
    )
    for j, (a, b) in enumerate(WINDOWS):
        ev[:, j, a] = 7.0
        ev[:, j, a + 1] = 12 / EVE - 7
    z = np.zeros(24)
    states(ev, hp, z, z, tout)
    return ev, hp, z.copy(), z.copy()


def netpower(s):
    ev, hp, c, d = s
    x = ev.sum(axis=1) + hp
    x = x.copy()
    x[-1] += c - d
    return x


def evaluate(grid, s, tout, label, quarter=True):
    if s is not None:
        e, t = states(*s, tout)
        ev, hp, c, d = s
    rows = []
    ys = []
    for k in range(96 if quarter else 24):
        h = k // 4 if quarter else k
        if s is None:
            y, r = grid.solve(k, np.zeros(3) if grid.added else None, hourly=not quarter)
            r.update(ev_kw=0.0, hp_kw=0.0, charge_kw=0.0, discharge_kw=0.0)
        else:
            y, r = grid.solve(
                k, ev[:, :, h].sum(axis=1) + hp[:, h], c[h] - d[h], hourly=not quarter
            )
            r.update(
                ev_kw=ev[:, :, h].sum(),
                hp_kw=hp[:, h].sum(),
                charge_kw=c[h],
                discharge_kw=d[h],
                soc_hour_start_pct=100 * e[h] / BE,
            )
        r.update(scenario=label, slot=k, hour=h)
        rows.append(r)
        ys.append(y)
    return np.array(ys), pd.DataFrame(rows)


class LP:
    def __init__(self):
        self.bounds = []
        self.eq = []
        self.be = []
        self.ub = []
        self.bu = []

    def block(self, shape, lo=0.0, hi=None):
        n = int(np.prod(shape))
        a = len(self.bounds)
        self.bounds.extend([(lo, hi)] * n)
        return np.arange(a, a + n).reshape(shape)

    def row(self):
        return np.zeros(len(self.bounds))

    def fix(self, i, v=0):
        self.bounds[int(i)] = (v, v)

    def equal(self, r, v):
        self.eq.append(r)
        self.be.append(v)

    def upper(self, r, v):
        self.ub.append(r)
        self.bu.append(v)

    def run(self, c):
        res = linprog(
            c,
            A_eq=np.array(self.eq),
            b_eq=self.be,
            A_ub=np.array(self.ub),
            b_ub=self.bu,
            bounds=self.bounds,
            method='highs',
        )
        if not res.success:
            raise RuntimeError('LP: ' + res.message)
        return res


def optimise(grid, tout, anchor, base, mode, trust=20.0):
    lp = LP()
    ev = lp.block((3, 2, 24), 0, 7)
    hp = lp.block((3, 24), 0, HP)
    t = lp.block((3, 25), 20, 22)
    c = lp.block((24,), 0, BP)
    d = lp.block((24,), 0, BP)
    e = lp.block((25,), 0.2 * BE, 0.9 * BE)
    count = 3 if mode == 'independent' else 1
    imp = lp.block((count, 24))
    exp = lp.block((count, 24))
    peak = lp.block((count,))
    slack = lp.block((1,), 0, None if mode == 'network' else 0)[0]
    cop = np.clip(2.5 + 0.08 * (tout - 2), 2, 4)
    for b in range(3):
        for j, (a, z) in enumerate(WINDOWS):
            r = lp.row()
            r[ev[b, j]] = EVE
            lp.equal(r, 12.0)
            for h in range(24):
                if not a <= h < z:
                    lp.fix(ev[b, j, h])
        lp.fix(t[b, 0], 21.0)
        lp.fix(t[b, -1], 21.0)
        for h in range(24):
            r = lp.row()
            r[t[b, h + 1]] = 1
            r[t[b, h]] = -A
            r[hp[b, h]] = -(1 - A) * cop[h] / UA
            lp.equal(r, (1 - A) * tout[h])
    lp.fix(e[0], 0.2 * BE)
    lp.fix(e[-1], 0.2 * BE)
    for h in range(24):
        if h not in [11, 12, 13]:
            lp.fix(c[h])
        if h not in [18, 19, 20]:
            lp.fix(d[h])
        r = lp.row()
        r[e[h + 1]] = 1
        r[e[h]] = -1
        r[c[h]] = -ETA
        r[d[h]] = 1 / ETA
        lp.equal(r, 0.0)
        if mode == 'independent':
            parts = [lp.row() for _ in range(3)]
            parts[0][ev[:, :, h].ravel()] = 1
            parts[1][hp[:, h]] = 1
            parts[2][c[h]] = 1
            parts[2][d[h]] = -1
            offsets = [base[h, -1]] * 3
        else:
            x = netpower(anchor)[:, h]
            ae, ah, ac, ad = anchor
            load = ae[:, :, h].sum(axis=1) + ah[:, h]
            bat = ac[h] - ad[h]
            y, _ = grid.solve(h, load, bat, hourly=True)
            J = []
            rows = []
            for b in range(3):
                v = load.copy()
                v[b] += 1.0
                yp, _ = grid.solve(h, v, bat, hourly=True)
                J.append(yp - y)
                r = lp.row()
                r[ev[b, :, h]] = 1
                r[hp[b, h]] = 1
                if b == 2:
                    r[c[h]] = 1
                    r[d[h]] = -1
                rows.append(r)
                lp.upper(r, x[b] + trust)
                lp.upper(-r, -x[b] + trust)
            J = np.array(J).T
            offset = y - J @ x
            coeff = J @ np.array(rows)
            parts = [coeff[-1].copy()]
            offsets = [offset[-1]]
            if mode == 'network':
                for k in range(len(y) - 1):
                    if np.isfinite(grid.hi[k]):
                        r = coeff[k].copy()
                        r[slack] = -1
                        lp.upper(r, grid.hi[k] - 0.05 - offset[k])
                    if np.isfinite(grid.lo[k]):
                        r = -coeff[k].copy()
                        r[slack] = -1
                        lp.upper(r, offset[k] - grid.lo[k] - 0.05)
        for j, (r, off) in enumerate(zip(parts, offsets)):
            r[imp[j, h]] = -1
            r[exp[j, h]] = 1
            lp.equal(r, -off)
            r = lp.row()
            r[imp[j, h]] = 1
            r[peak[j]] = -1
            lp.upper(r, 0.0)
    cost = lp.row()
    cost[imp] = 1.0
    cost[exp] = 0.25
    cost[peak] = 3.0
    cost[c] = 0.02
    cost[d] = 0.02
    if mode == 'network':
        first = lp.row()
        first[slack] = 1
        res = lp.run(first)
        lp.bounds[slack] = (0, max(0, res.x[slack]) + 1e-7)
    res = lp.run(cost)
    x = res.x
    s = tuple(np.maximum(x[i], 0) for i in (ev, hp, c, d))
    ee, tt = states(*s, tout)
    require(
        np.allclose(ee, x[e], atol=EPS, rtol=0) and np.allclose(tt, x[t], atol=EPS, rtol=0),
        'LP state verification',
    )
    return s, float(res.x[slack])


def summary(g):
    return dict(
        scenario=g.scenario.iloc[0],
        peak_import_kw=g.import_kw.max(),
        peak_export_kw=g.export_kw.max(),
        min_vm_pu=g.min_vm_pu.min(),
        max_vm_pu=g.max_vm_pu.max(),
        max_line_pct=g.max_line_pct.max(),
        max_trafo_pct=g.max_trafo_pct.max(),
        violation_quarters=int(g.violation.sum()),
        violation_hours=int(g.loc[g.violation, 'hour'].nunique()),
        import_kwh=DT * g.import_kw.sum(),
        export_kwh=DT * g.export_kw.sum(),
        loss_kwh=DT * g.loss_kw.sum(),
        ev_battery_kwh=DT * EVE * g.ev_kw.sum(),
        hp_kwh=DT * g.hp_kw.sum(),
        charge_kwh=DT * g.charge_kw.sum(),
        discharge_kwh=DT * g.discharge_kw.sum(),
        native_load_kwh=DT * g.native_load_kw.sum(),
        sgen_kwh=DT * g.sgen_kw.sum(),
        battery_loss_kwh=DT * ((1 - ETA) * g.charge_kw + (1 / ETA - 1) * g.discharge_kw).sum(),
        integrated_p_residual_kwh=DT * g.p_error_kw.sum(),
        max_p_error_kw=g.p_error_kw.abs().max(),
        max_q_error_kvar=g.q_error_kvar.abs().max(),
    )


def score(g):
    return (
        DT
        * (
            g.import_kw.sum()
            + 0.25 * g.export_kw.sum()
            + 0.02 * (g.charge_kw + g.discharge_kw).sum()
        )
        + 3 * g.import_kw.max()
    )


def main():
    ap = argparse.ArgumentParser(__doc__)
    ap.add_argument('--day-index', type=int, default=0)
    ap.add_argument('--der', action='store_true')
    ap.add_argument('--empirical', type=Path)
    args = ap.parse_args()
    require(args.day_index >= 0, 'Day index must be nonnegative')
    import pandapower as pp
    import simbench as sb

    net = sb.get_simbench_net(CODE)
    tables, times = native_profiles(net, sb, args.day_index)
    native_times = times.copy()
    exp = '010' if args.empirical else '009'
    tout = OUTDOOR.copy()
    prov = {}
    if args.empirical:
        tout, times, prov = empirical_transfer(net, tables, args.empirical)
    root = (
        ROOT
        / 'results'
        / f'experiment_{exp}'
        / f'day_{args.day_index:03d}_{"der" if args.der else "baseline"}'
    )
    if args.empirical:
        root = (
            root / pd.to_datetime(times[0], utc=True).tz_convert('Europe/Zurich').date().isoformat()
        )
    root.mkdir(parents=True, exist_ok=True)
    print(
        'Network:',
        CODE,
        'Python:',
        platform.python_version(),
        'pandapower:',
        version('pandapower'),
        'simbench:',
        version('simbench'),
        flush=True,
    )
    print('Native profile day:', native_times[0], 'to', native_times[-1], flush=True)
    print(
        'AC solver: Newton-Raphson, DC initialisation, max 30 iterations, voltage angles enabled',
        flush=True,
    )
    print('Native transformer phase shifts (degrees):', net.trafo.shift_degree.tolist(), flush=True)
    print(
        'Native element counts:',
        {e: len(net[e]) for e in ('bus', 'line', 'trafo', 'load', 'sgen', 'switch', 'ext_grid')},
        flush=True,
    )
    for e in ('load', 'sgen'):
        net[e].to_csv(root / f'native_{e}_inventory.csv')
        print(e, 'profiles:', net[e].profile.value_counts(dropna=False).to_dict(), flush=True)
    buses = []
    if args.der:
        candidates = net.load[
            net.load.in_service & net.load.profile.astype(str).str.upper().str.startswith('H0')
        ]
        require(candidates.bus.nunique() >= 3, 'Fewer than three residential H0 load buses')
        buses = (
            candidates.groupby('bus')
            .p_mw.sum()
            .sort_values(ascending=False, kind='stable')
            .head(3)
            .index.tolist()
        )
    grid = Grid(net, pp, tables, buses)
    _, g = evaluate(
        grid, None, tout, 'Native baseline' if not args.empirical else 'Empirical-shape baseline'
    )
    cases = [g]
    history = []
    schedules = {}
    print('Baseline:', summary(g), flush=True)
    if args.der:
        base, _ = evaluate(grid, None, tout, 'hourly baseline', quarter=False)
        fixed = uncontrolled(tout)
        _, gf = evaluate(grid, fixed, tout, 'Uncontrolled devices')
        cases.append(gf)
        schedules['Uncontrolled devices'] = fixed
        ind, _ = optimise(grid, tout, fixed, base, 'independent')
        _, gi = evaluate(grid, ind, tout, 'Independent flexibility')
        cases.append(gi)
        schedules['Independent flexibility'] = ind
        for mode, label in [
            ('joint', 'Joint without network limits'),
            ('network', 'Network-aware coordinated'),
        ]:
            anchor = ind
            best = None
            for i in range(3):
                s, slack = optimise(grid, tout, anchor, base, mode, trust=20 if i < 2 else 10)
                _, r = evaluate(grid, s, tout, label)
                key = (
                    (score(r),)
                    if mode == 'joint'
                    else (int(r.violation.any()), r.severity_pct_points.max(), score(r))
                )
                history.append(
                    dict(
                        scenario=label,
                        iteration=i + 1,
                        lp_slack_pct_points=slack,
                        quarter_violations=int(r.violation.sum()),
                        score=score(r),
                    )
                )
                print(history[-1], flush=True)
                if best is None or key < best[0]:
                    best = (key, s, r)
                anchor = s
            cases.append(best[2])
            schedules[label] = best[1]
    result = pd.concat(cases, ignore_index=True)
    result['timestamp'] = result.slot.map(dict(enumerate(times)))
    sums = pd.DataFrame([summary(r) for r in cases])
    result.to_csv(root / 'quarter_hour_results.csv', index=False)
    sums.to_csv(root / 'daily_summary.csv', index=False)
    result[result.violation].to_csv(root / 'violations.csv', index=False)
    if history:
        pd.DataFrame(history).to_csv(root / 'iteration_history.csv', index=False)
    if schedules:
        rows = []
        for label, s in schedules.items():
            e, t = states(*s, tout)
            ev, hp, c, d = s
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
        pd.DataFrame(rows).to_csv(root / 'device_schedule.csv', index=False)
    metadata = dict(
        experiment=exp,
        code=CODE,
        day_index=args.day_index,
        versions={x: version(x) for x in ['pandapower', 'simbench', 'numpy', 'pandas', 'scipy']},
        python=sys.version,
        native_source='SimBench bundled data, ODbL 1.0',
        native_timestamps=native_times,
        timestamps=times,
        der_buses=buses,
        temperature_source=(
            'ERA5-Land via Open-Meteo'
            if args.empirical
            else 'Illustrative Experiment 008 temperature scenario; not observed weather'
        ),
        empirical_provenance=prov,
        limit_basis='Research thresholds 0.95–1.05 pu all buses; 100% line/transformer',
        der_assumptions='6 EVs (72 kWh target), 3 equivalent heat groups, 15 kW/75 kWh storage; quarter scale of Experiment 008; added electrification, not observed adoption',
        optimisation='Hourly mean AC sensitivities, 3 iterations, validated at 96 native quarter hours, not global AC OPF',
    )
    metadata['ac_solver'] = dict(
        algorithm='nr',
        init='dc',
        max_iteration=30,
        calculate_voltage_angles=True,
        numba=False,
        check_connectivity=True,
    )
    (root / 'provenance.json').write_text(json.dumps(metadata, indent=2, default=str))
    print(sums.round(5).to_string(index=False))
    print('Actual AC records:', len(result), 'Outputs:', root)
    if args.der and not cases[-2].violation.any():
        print(
            'Joint without explicit network constraints is already AC feasible at all sampled quarters; do not claim extra feasibility benefit.'
        )
    if args.der:
        print(
            'NETWORK-AWARE:',
            'AC FEASIBLE' if not cases[-1].violation.any() else 'AC VIOLATIONS REMAIN',
        )


if __name__ == '__main__':
    main()
