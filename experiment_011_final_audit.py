"""Read-only verification of local Experiment 011 outputs. No AC reruns."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from experiment_011_combined import plan, LABELS

ROOT = Path(__file__).resolve().parent / 'results/experiment_011'


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def audit(folder, count, labels=None, factor=1, combined=False):
    g = pd.read_csv(folder / 'quarter_hour_results.csv')
    s = pd.read_csv(folder / 'daily_summary.csv')
    a = pd.read_csv(folder / 'device_audit.csv')
    check(
        len(g) == count * 96 and len(s) == count and len(a) == count - 1,
        f'{folder}: incomplete records',
    )
    check(
        g.scenario.nunique() == count
        and s.scenario.is_unique
        and set(g.scenario) == set(s.scenario),
        f'{folder}: scenario mismatch',
    )
    if labels is not None:
        check(set(s.scenario) == set(labels), f'{folder}: unexpected scenario')
    for name, z in g.groupby('scenario'):
        check(
            sorted(z.slot.tolist()) == list(range(96)), f'{folder}: missing/duplicate slots {name}'
        )
        ss = s.set_index('scenario').loc[name]
        check(int(z.violation.sum()) == int(ss.violation_quarters), f'{folder}: violation mismatch')
        for c, v in [
            ('peak_import_kw', z.import_kw.max()),
            ('peak_export_kw', z.export_kw.max()),
            ('max_trafo_pct', z.max_trafo_pct.max()),
        ]:
            check(np.isclose(ss[c], v, rtol=0, atol=1e-7), f'{folder}: {c} mismatch')
    if combined:
        meta = json.loads((folder / 'provenance.json').read_text())
        check(
            meta['status'] == 'COMPLETE'
            and meta['attempted_final_records'] == count * 96
            and meta['converged_final_records'] == count * 96
            and g.converged.all(),
            f'{folder}: nonconvergence or incomplete',
        )
        check(pd.read_csv(folder / 'errors.csv').empty, f'{folder}: recorded errors')
    for c in ['p_error_kw', 'q_error_kvar']:
        check(np.isfinite(g[c]).all() and g[c].abs().max() < 0.01, f'{folder}: invalid {c}')
    residual = (
        s.import_kwh
        + s.sgen_kwh
        - s.export_kwh
        - s.native_load_kwh
        - s.ev_battery_kwh / 0.95
        - s.hp_kwh
        - s.battery_loss_kwh
        - s.loss_kwh
    )
    check(np.isfinite(residual).all() and residual.abs().max() < 1e-5, f'{folder}: energy balance')
    check(
        np.allclose(residual, s.whole_system_balance_kwh, rtol=0, atol=1e-7),
        f'{folder}: saved energy balance mismatch',
    )
    check(
        np.allclose(
            s.ev_battery_kwh,
            [0 if 'baseline' in label.lower() else 72 * factor for label in s.scenario],
            rtol=0,
            atol=1e-5,
        ),
        f'{folder}: EV energy',
    )
    for col, low, high in [
        ('min_soc_pct', 20, 90),
        ('max_soc_pct', 20, 90),
        ('final_soc_pct', 20, 20),
        ('min_temp_c', 20, 22),
        ('max_temp_c', 20, 22),
        ('final_temp_error_c', 0, 1e-5),
    ]:
        check(
            np.isfinite(a[col]).all() and a[col].between(low - 1e-4, high + 1e-4).all(),
            f'{folder}: device {col}',
        )
    evcol = 'max_per_ev_energy_error_kwh' if combined else 'max_ev_energy_error_kwh'
    check(np.isfinite(a[evcol]).all() and a[evcol].abs().max() < 1e-5, f'{folder}: per-EV error')
    return dict(
        records=len(g),
        p=g.p_error_kw.abs().max(),
        q=g.q_error_kvar.abs().max(),
        energy=residual.abs().max(),
        violations=int(g.violation.sum()),
        feasible=int((s.violation_quarters == 0).sum()),
    )


def main():
    manifest = pd.read_csv(ROOT / 'day_selection/selected_days.csv')
    check(manifest.date.nunique() == 7, 'Expected seven selected dates')
    stats = {}
    stats['011A'] = [audit(ROOT / 'multiday' / d, 5) for d in manifest.date.unique()]
    for spec in plan():
        f = ROOT / 'combined' / spec['stage'] / spec['id']
        check(
            json.loads((f / 'provenance.json').read_text())['spec'] == spec,
            f'{f}: configuration mismatch',
        )
        stats.setdefault(spec['stage'], []).append(audit(f, 5, LABELS, spec['factor'], True))
    check(pd.read_csv(ROOT / 'combined/failures.csv').empty, 'Combined failures recorded')
    screen = pd.read_csv(ROOT / 'stress_screen/quarter_hour_results.csv')
    check(len(screen) == 1920 and screen.converged.all(), 'Full stress screen incomplete')
    for stage, items in stats.items():
        print(
            stage,
            'configurations:',
            len(items),
            'records:',
            sum(x['records'] for x in items),
            'feasible scenario-days:',
            sum(x['feasible'] for x in items),
            'violation records:',
            sum(x['violations'] for x in items),
        )
        for k in ['p', 'q', 'energy']:
            print('  Max', k, 'residual:', max(x[k] for x in items))
    print('Stress screen records:', len(screen), 'converged:', int(screen.converged.sum()))
    print('EXPERIMENT 011 FINAL AUDIT PASSED')


if __name__ == '__main__':
    main()
