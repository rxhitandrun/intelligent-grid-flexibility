"""012: balanced AC weighted least squares using simulated noisy sensors.
Run --self-test, then --all. Requires existing pandapower/SimBench environment.
No real sensor measurements, no changes to previous experiments.
"""

from pathlib import Path
import argparse, copy, json
from importlib.metadata import version
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results/experiment_012'


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


class Model:
    def __init__(self, Y, Yf, Yt, ref, angle):
        self.Y = np.asarray(Y)
        self.Yf = np.asarray(Yf)
        self.Yt = np.asarray(Yt)
        self.n = len(Y)
        self.ref = ref
        self.angle = angle
        self.other = np.delete(np.arange(self.n), ref)
        self.nx = 2 * self.n - 1
        self.kind = np.repeat(['V', 'P', 'Q', 'If', 'It'], [self.n] * 3 + [len(Yf), len(Yt)])
        self.index = np.concatenate(
            [np.arange(self.n)] * 3 + [np.arange(len(Yf)), np.arange(len(Yt))]
        )

    def pack(self, V):
        return np.r_[abs(V), np.angle(V[self.other] / V[self.ref]) + self.angle]

    def voltage(self, x):
        a = np.full(self.n, self.angle)
        a[self.other] = x[self.n :]
        return x[: self.n] * np.exp(1j * a)

    def measure(self, x):
        v = self.voltage(x)
        s = v * np.conj(self.Y @ v)
        return np.r_[abs(v), s.real, s.imag, abs(self.Yf @ v), abs(self.Yt @ v)]

    def jac(self, x):
        # Central finite differences, no dependency on private scipy APIs.
        step = 1e-6
        eye = np.eye(self.nx) * step
        return np.column_stack(
            [(self.measure(x + d) - self.measure(x - d)) / (2 * step) for d in eye]
        )

    def sigma(self, z):
        # Assumed one-sigma error in pu, not manufacturer specifications.
        return np.where(self.kind == 'V', 0.003, np.maximum(0.0001, 0.02 * np.abs(z)))


def fit(m, z, sigma, mask, x0):
    j0 = m.jac(x0)[mask] / sigma[mask, None]
    # Local rank is assessed at the initial state; also report final rank.
    rank = int(np.linalg.matrix_rank(j0, tol=1e-7))
    out = dict(measurements=int(mask.sum()), states=m.nx, initial_rank=rank)
    if rank < m.nx:
        return None, dict(out, status='RANK_DEFICIENT_AT_INITIAL_STATE', final_rank=None)
    f = lambda x: (m.measure(x)[mask] - z[mask]) / sigma[mask]
    j = lambda x: m.jac(x)[mask] / sigma[mask, None]
    low = np.r_[np.full(m.n, 0.5), x0[m.n :] - np.pi]
    high = np.r_[np.full(m.n, 1.5), x0[m.n :] + np.pi]
    r = least_squares(
        f,
        x0,
        jac=j,
        bounds=(low, high),
        x_scale='jac',
        max_nfev=150,
        ftol=1e-10,
        xtol=1e-10,
        gtol=1e-10,
    )
    J = j(r.x)
    rank_final = int(np.linalg.matrix_rank(J, tol=1e-7))
    h = np.clip(np.sum((J @ np.linalg.pinv(J)) * np.eye(len(J)), axis=1), 0, 1)
    norm = np.abs(r.fun) / np.sqrt(np.maximum(1 - h, 1e-10))
    norm[1 - h < 1e-8] = np.nan  # critical measurements cannot be diagnosed by residual
    out.update(
        status='ESTIMATED' if r.success and rank_final == m.nx else 'ESTIMATION_FAILED',
        final_rank=rank_final,
        weighted_residual_ss=float(r.fun @ r.fun),
        nfev=r.nfev,
    )
    return (r.x, norm) if out['status'] == 'ESTIMATED' else None, out


def errors(m, x, truth):
    v = m.voltage(x)
    e = abs(v) - abs(truth)
    a = np.degrees(np.angle(v * np.conj(truth)))
    return dict(
        vm_mae_pu=float(np.mean(abs(e))),
        vm_rmse_pu=float(np.sqrt(np.mean(e**2))),
        angle_mae_deg=float(np.mean(abs(a))),
        angle_rmse_deg=float(np.sqrt(np.mean(a**2))),
    )


def trials(m, truth, x0, name, slot, ntrial):
    clean = m.measure(m.pack(truth))
    sigma = m.sigma(clean)
    rows = []
    full = np.ones(len(clean), bool)
    no_i = ~np.isin(m.kind, ['If', 'It'])
    v_only = m.kind == 'V'
    # Noiseless exact-recovery check using independent starting point.
    est, meta = fit(m, clean, sigma, full, x0)
    require(est is not None, 'Noiseless estimator failed')
    err = errors(m, est[0], truth)
    require(
        err['vm_rmse_pu'] < 1e-7 and err['angle_rmse_deg'] < 1e-5, 'Noiseless recovery mismatch'
    )
    rows.append(dict(network=name, slot=slot, trial=-1, case='noiseless', **meta, **err))
    for trial in range(ntrial):
        rng = np.random.default_rng(12000 + slot * 100 + trial)
        z = clean + rng.normal(size=len(clean)) * sigma
        missing = rng.random(len(clean)) >= 0.35
        bad = int(rng.choice(np.flatnonzero(m.kind == 'V')))
        corrupt = z.copy()
        corrupt[bad] += 8 * sigma[bad]
        for label, mask, obs in [
            ('full', full, z),
            ('no_current', no_i, z),
            ('random_missing_35pct', missing, z),
            ('voltage_only', v_only, z),
            ('bad_data_raw', full, corrupt),
            ('bad_data_screened', full.copy(), corrupt),
        ]:
            est, meta = fit(m, obs, sigma, mask, x0)
            removed = -1
            if label == 'bad_data_screened' and est is not None:
                norm = est[1]
                if np.isfinite(norm).any() and np.nanmax(norm) > 3:
                    idx = int(np.flatnonzero(mask)[np.nanargmax(norm)])
                    mask[idx] = False
                    candidate, cm = fit(m, obs, sigma, mask, x0)
                    if candidate is not None:
                        est, meta, removed = candidate, cm, idx
            rec = dict(network=name, slot=slot, trial=trial, case=label, **meta)
            if est is not None:
                rec.update(errors(m, est[0], truth))
            if label.startswith('bad_data'):
                rec.update(
                    injected_index=bad, removed_index=removed, correct_identification=removed == bad
                )
            rows.append(rec)
    return rows


def dense(a):
    return a.toarray() if hasattr(a, 'toarray') else np.asarray(a)


def model_from_net(net):
    # Version-sensitive solved PPC interface: validate all dimensions and bus mapping.
    from pandapower.pypower.idx_bus import BUS_I, BUS_TYPE, REF, VM, VA

    ppc = net._ppc
    internal = ppc['internal']
    Y = dense(internal['Ybus'])
    Yf = dense(internal['Yf'])
    Yt = dense(internal['Yt'])
    bus = ppc['bus']
    n = len(Y)
    require(
        len(bus) == n and np.array_equal(bus[:, BUS_I], np.arange(n)),
        'PPC has excluded/reordered buses; adapter must be extended',
    )
    refs = np.flatnonzero(bus[:, BUS_TYPE] == REF)
    require(len(refs) == 1, 'Expected one reference bus')
    ref = int(refs[0])
    v = bus[:, VM] * np.exp(1j * np.radians(bus[:, VA]))
    lookup = net._pd2ppc_lookups['bus']
    ids = net.bus.index.to_numpy(int)
    mapped = np.asarray(lookup)[ids]
    require(np.all((mapped >= 0) & (mapped < n)), 'Invalid bus mapping')
    require(
        np.allclose(abs(v[mapped]), net.res_bus.loc[ids, 'vm_pu'], atol=1e-8, rtol=0),
        'PPC magnitude mapping mismatch',
    )
    require(
        np.max(
            np.abs(
                np.angle(v[mapped] * np.exp(-1j * np.radians(net.res_bus.loc[ids, 'va_degree'])))
            )
        )
        < 1e-7,
        'PPC angle mapping mismatch',
    )
    m = Model(Y, Yf, Yt, ref, float(np.angle(v[ref])))
    return (
        m,
        v,
        dict(
            base_mva=float(ppc['baseMVA']),
            bus_mapping={str(i): int(j) for i, j in zip(ids, mapped)},
            branch_rows=len(Yf),
            reference_internal_bus=ref,
        ),
    )


def runpp(pp, net):
    pp.runpp(
        net,
        algorithm='nr',
        init='dc',
        calculate_voltage_angles=True,
        numba=False,
        max_iteration=30,
        check_connectivity=True,
    )
    require(net.converged, 'Truth power flow failed')


def no_load_start(pp, net, m):
    n = copy.deepcopy(net)
    for el in ('load', 'sgen', 'storage', 'gen'):
        if el in n and 'in_service' in n[el]:
            n[el]['in_service'] = False
    runpp(pp, n)
    m0, v0, _ = model_from_net(n)
    require(m0.n == m.n and m0.ref == m.ref, 'No-load topology differs')
    require(
        np.allclose(m0.Y, m.Y, atol=1e-9, rtol=0),
        'No-load admittance differs; inspect shunt/ZIP assumptions',
    )
    return m.pack(v0)


def synthetic_network(pp):
    n = pp.create_empty_network(sn_mva=1.0)
    b = [pp.create_bus(n, vn_kv=0.4) for _ in range(3)]
    pp.create_ext_grid(n, b[0], vm_pu=1.02)
    for a, z in zip(b[:-1], b[1:]):
        pp.create_line_from_parameters(
            n,
            a,
            z,
            length_km=0.1,
            r_ohm_per_km=0.32,
            x_ohm_per_km=0.08,
            c_nf_per_km=0,
            max_i_ka=0.3,
        )
    pp.create_load(n, b[1], p_mw=0.035, q_mvar=0.01)
    pp.create_load(n, b[2], p_mw=0.025, q_mvar=0.008)
    pp.create_sgen(n, b[2], p_mw=0.015, q_mvar=0)
    return n


def self_test():
    y = 1 / (0.025 + 0.05j)
    Y = np.array([[y, -y], [-y, y]])
    yf = np.array([[y, -y]])
    m = Model(Y, yf, -yf, 0, 0.0)
    truth = np.array([1.02, 0.99 * np.exp(-0.035j)])
    x0 = np.array([1.0, 1.0, 0.0])
    z = m.measure(m.pack(truth))
    sig = m.sigma(z)
    est, meta = fit(m, z, sig, np.ones(len(z), bool), x0)
    require(
        est is not None and errors(m, est[0], truth)['vm_rmse_pu'] < 1e-8, 'Fixture recovery failed'
    )
    est, meta = fit(m, z, sig, m.kind == 'V', x0)
    require(est is None and meta['initial_rank'] == 2, 'Fixture rank failure')
    r = pd.DataFrame(trials(m, truth, x0, 'fixture', 0, 3))
    require(len(r) == 19, 'Trial fixture count')
    print('012 SELF-TEST PASSED: noiseless recovery, rank deficiency and noisy trials')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test', action='store_true')
    p.add_argument('--all', action='store_true')
    p.add_argument('--trials', type=int, default=10)
    a = p.parse_args()
    self_test()
    if a.self_test and not a.all:
        return
    require(a.all and a.trials > 0, 'Use --all (or --self-test)')
    require(not OUT.exists(), f'Output exists: {OUT}')
    import pandapower as pp, simbench as sb
    import benchmark_native_study as core

    rows = []
    mappings = {}
    n = synthetic_network(pp)
    runpp(pp, n)
    m, v, meta = model_from_net(n)
    x0 = no_load_start(pp, n, m)
    mappings['synthetic'] = meta
    rows += trials(m, v, x0, 'synthetic', 0, a.trials)
    n = sb.get_simbench_net(core.CODE)
    tables, _ = core.native_profiles(n, sb, 33)
    grid = core.Grid(n, pp, tables)
    for slot in (0, 48, 76, 92):
        grid.solve(slot)
        m, v, meta = model_from_net(n)
        x0 = no_load_start(pp, n, m)
        mappings[str(slot)] = meta
        rows += trials(m, v, x0, 'SimBench', slot, a.trials)
        print('012 benchmark slot', slot, 'complete', flush=True)
    df = pd.DataFrame(rows)
    summary = (
        df[df.trial >= 0]
        .groupby(['network', 'case'], sort=False)
        .agg(
            trials=('status', 'size'),
            estimated=('status', lambda s: int((s == 'ESTIMATED').sum())),
            mean_vm_mae_pu=('vm_mae_pu', 'mean'),
            mean_vm_rmse_pu=('vm_rmse_pu', 'mean'),
            mean_angle_rmse_deg=('angle_rmse_deg', 'mean'),
            correct_identifications=('correct_identification', 'sum'),
        )
        .reset_index()
    )
    OUT.mkdir(parents=True)
    df.to_csv(OUT / 'trials.csv', index=False)
    summary.to_csv(OUT / 'summary.csv', index=False)
    (OUT / 'provenance.json').write_text(
        json.dumps(
            dict(
                versions={p: version(p) for p in ('pandapower', 'simbench', 'numpy', 'scipy')},
                mappings=mappings,
                trials_per_snapshot=a.trials,
                noise='Independent Gaussian synthetic V sigma .003 pu, P/Q/I sigma max(.0001 pu, .02 abs(truth)); one voltage sensor corrupted +8 sigma; residual threshold 3; removal at most one.',
                limitations='Balanced positive-sequence AC model, simulated sensors, local Jacobian rank only. No load prior; no-load initialization, known reference angle. Internal PPC branch row IDs, currents per-unit. No real-world observability claim.',
            ),
            indent=2,
        )
    )
    print(summary.to_string(index=False))
    print('EXPERIMENT 012 COMPLETE | trial rows:', len(df))


if __name__ == '__main__':
    main()
