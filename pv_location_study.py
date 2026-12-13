"""Experiment 003: balanced AC PV capacity and placement study.

Run: python pv_location_study.py
Outputs: results/experiment_003/ (relative to this script).
The original residential_network.py is kept unchanged as a reference.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # Save figures without opening a GUI window.
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pandapower as pp

BUS_NAMES = ("A", "B", "C")
P_LOAD_KW = 50.0
POWER_FACTOR = 0.95
V_MIN, V_MAX = 0.95, 1.05
LOADING_MAX = 100.0
TOL = 1e-6  # MW/Mvar, equivalent to 1 W/var
CAPACITIES_KW = tuple(range(0, 301, 30))
PLACEMENTS = {
    "A": (1.0, 0.0, 0.0),
    "B": (0.0, 1.0, 0.0),
    "C": (0.0, 0.0, 1.0),
    "Distributed": (1 / 3, 1 / 3, 1 / 3),
}
OUTPUT = Path(__file__).resolve().parent / "results" / "experiment_003"


def build_network(pv_by_bus_kw, load_scale=1.0):
    """Return a new network and residential bus indices for each scenario."""
    if not set(pv_by_bus_kw).issubset(BUS_NAMES):
        raise ValueError("PV locations must be A, B or C")
    if not np.isfinite(load_scale) or load_scale < 0:
        raise ValueError("Load scale must be finite and non-negative")
    if any(not np.isfinite(p) or p < 0 for p in pv_by_bus_kw.values()):
        raise ValueError("PV output must be finite and non-negative")

    net = pp.create_empty_network(name="Residential feeder", f_hz=50.0)
    hv = pp.create_bus(net, vn_kv=11.0, name="HV Grid")
    lv = pp.create_bus(net, vn_kv=0.4, name="LV Substation")
    buses = {name: pp.create_bus(net, vn_kv=0.4, name=f"Residential {name}") for name in BUS_NAMES}
    pp.create_ext_grid(net, bus=hv, vm_pu=1.0, name="External Grid")
    pp.create_transformer_from_parameters(
        net,
        hv_bus=hv,
        lv_bus=lv,
        sn_mva=0.4,
        vn_hv_kv=11.0,
        vn_lv_kv=0.4,
        vk_percent=4.0,
        vkr_percent=1.0,
        pfe_kw=0.8,
        i0_percent=0.5,
        shift_degree=30,
        name="Distribution Transformer",
    )
    chain = [lv, *buses.values()]
    for i, (start, end) in enumerate(zip(chain[:-1], chain[1:]), 1):
        pp.create_line(
            net,
            from_bus=start,
            to_bus=end,
            length_km=0.1,
            std_type="NAYY 4x150 SE",
            name=f"Cable {i}",
        )

    p_kw = P_LOAD_KW * load_scale
    q_kvar = p_kw * np.tan(np.arccos(POWER_FACTOR))
    for name, bus in buses.items():
        pp.create_load(
            net, bus=bus, p_mw=p_kw / 1000, q_mvar=q_kvar / 1000, name=f"Residential Load {name}"
        )
        pv_kw = pv_by_bus_kw.get(name, 0.0)
        if pv_kw > 0:
            pp.create_sgen(
                net, bus=bus, p_mw=pv_kw / 1000, q_mvar=0.0, name=f"PV Residential {name}"
            )
    return net, buses


def check_close(actual, expected, label, atol=TOL):
    if not np.isclose(actual, expected, atol=atol, rtol=0):
        raise AssertionError(f"{label}: expected {expected}, got {actual}")


def solve_case(pv_by_bus_kw, load_scale=1.0):
    """Solve and validate a scenario; violations are results, not errors."""
    net, buses = build_network(pv_by_bus_kw, load_scale)
    pp.runpp(net, algorithm="nr", numba=False)
    if not net.converged:
        raise RuntimeError("AC power flow did not converge")
    expected_counts = {
        "bus": 5,
        "ext_grid": 1,
        "trafo": 1,
        "line": 3,
        "load": 3,
        "sgen": sum(p > 0 for p in pv_by_bus_kw.values()),
    }
    for element, count in expected_counts.items():
        if len(net[element]) != count:
            raise AssertionError(f"Incorrect {element} count")
    for table, cols in {
        "res_bus": ["vm_pu", "va_degree"],
        "res_line": ["p_from_mw", "pl_mw", "ql_mvar", "loading_percent"],
        "res_trafo": ["pl_mw", "ql_mvar", "loading_percent"],
        "res_ext_grid": ["p_mw", "q_mvar"],
        "res_load": ["p_mw", "q_mvar"],
        "res_sgen": ["p_mw", "q_mvar"],
    }.items():
        if not np.isfinite(net[table][cols].to_numpy(dtype=float)).all():
            raise AssertionError(f"Missing or non-finite values in {table}")

    pg, qg = net.res_ext_grid[["p_mw", "q_mvar"]].sum()
    pdemand, qdemand = net.res_load[["p_mw", "q_mvar"]].sum()
    ppv, qpv = net.res_sgen[["p_mw", "q_mvar"]].sum()
    ploss = net.res_line.pl_mw.sum() + net.res_trafo.pl_mw.sum()
    qnet = net.res_line.ql_mvar.sum() + net.res_trafo.ql_mvar.sum()
    p_error = pg + ppv - pdemand - ploss
    q_error = qg + qpv - qdemand - qnet
    check_close(pdemand, 3 * P_LOAD_KW * load_scale / 1000, "Active demand")
    check_close(qdemand, pdemand * np.tan(np.arccos(POWER_FACTOR)), "Reactive demand")
    check_close(ppv, sum(pv_by_bus_kw.values()) / 1000, "PV generation")
    check_close(qpv, 0.0, "PV reactive generation")
    check_close(p_error, 0.0, "Active power balance")
    check_close(q_error, 0.0, "Reactive power balance")
    for name, bus in buses.items():
        indices = net.sgen.index[net.sgen.bus == bus]
        check_close(
            net.res_sgen.loc[indices, "p_mw"].sum(),
            pv_by_bus_kw.get(name, 0.0) / 1000,
            f"PV at {name}",
        )

    v = net.res_bus.vm_pu
    lines = net.res_line.loading_percent
    trafo = net.res_trafo.loading_percent
    voltage_ok = bool(v.between(V_MIN, V_MAX).all())
    line_ok = bool((lines <= LOADING_MAX).all())
    trafo_ok = bool((trafo <= LOADING_MAX).all())
    row = {
        "pv_kw": float(ppv * 1000),
        "demand_kw": float(pdemand * 1000),
        "grid_kw": float(pg * 1000),
        "grid_kvar": float(qg * 1000),
        "loss_kw": float(ploss * 1000),
        "min_vm_pu": float(v.min()),
        "max_vm_pu": float(v.max()),
        "max_line_pct": float(lines.max()),
        "trafo_pct": float(trafo.max()),
        "grid_export": bool(pg < -TOL),
        "voltage_ok": voltage_ok,
        "line_ok": line_ok,
        "trafo_ok": trafo_ok,
        "feasible": voltage_ok and line_ok and trafo_ok,
        "p_error_kw": float(p_error * 1000),
        "q_error_kvar": float(q_error * 1000),
    }
    for name, bus in buses.items():
        row[f"pv_{name}_kw"] = pv_by_bus_kw.get(name, 0.0)
        row[f"v_{name}_pu"] = float(v.at[bus])
    for i, idx in enumerate(net.line.index, 1):
        row[f"cable_{i}_pct"] = float(lines.at[idx])
        row[f"cable_{i}_from_kw"] = float(net.res_line.at[idx, "p_from_mw"] * 1000)
    return row


def regression_check():
    """Compare with the published, rounded Experiment 002 results."""
    row = solve_case({"B": 30.0, "C": 30.0})
    for key, value, tol in [
        ("grid_kw", 92.985, 0.002),
        ("loss_kw", 2.985, 0.002),
        ("min_vm_pu", 0.967521, 0.000002),
        ("max_line_pct", 56.354, 0.002),
        ("trafo_pct", 26.750, 0.002),
        ("grid_kvar", 52.945, 0.002),
    ]:
        check_close(row[key], value, f"Reference {key}", tol)
    if not row["feasible"]:
        raise AssertionError("Reference case should be feasible")
    return row


def run_sweep():
    rows = []
    for placement, fractions in PLACEMENTS.items():
        for capacity in CAPACITIES_KW:
            allocation = {name: capacity * fraction for name, fraction in zip(BUS_NAMES, fractions)}
            row = solve_case(allocation)
            check_close(row["pv_kw"], capacity, "Sweep capacity")
            row["placement"] = placement
            rows.append(row)
    df = pd.DataFrame(rows)
    if len(df) != len(PLACEMENTS) * len(CAPACITIES_KW):
        raise AssertionError("Incorrect number of scenarios")
    if df.duplicated(["placement", "pv_kw"]).any():
        raise AssertionError("Duplicate scenarios")
    # Every zero-PV allocation must yield the same electrical result.
    zero = df.loc[df.pv_kw == 0].select_dtypes(include="number")
    if len(zero) != len(PLACEMENTS):
        raise AssertionError("Missing zero-PV reference cases")
    if not np.allclose(zero.to_numpy(), zero.iloc[0].to_numpy(), atol=1e-8, rtol=0):
        raise AssertionError("Zero-PV cases are inconsistent")
    return df


def make_plot(df, output):
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    for name, group in df.groupby("placement", sort=False):
        group = group.sort_values("pv_kw")
        for ax, col in zip(axes.flat, ("min_vm_pu", "max_vm_pu", "max_line_pct", "loss_kw")):
            ax.plot(group.pv_kw, group[col], marker="o", markersize=3, label=name)
    for ax, ylabel in zip(
        axes.flat,
        (
            "Minimum voltage (p.u.)",
            "Maximum voltage (p.u.)",
            "Maximum cable loading (%)",
            "Active losses (kW)",
        ),
    ):
        ax.set_xlabel("Total PV output (kW)")
        ax.set_ylabel(ylabel)
        ax.grid(alpha=0.25)
    axes[0, 0].axhline(V_MIN, linestyle="--", color="black", linewidth=1)
    axes[0, 1].axhline(V_MAX, linestyle="--", color="black", linewidth=1)
    axes[1, 0].axhline(LOADING_MAX, linestyle="--", color="black", linewidth=1)
    axes[0, 0].legend(title="PV placement")
    fig.suptitle("Synthetic 11 kV / 400 V feeder: PV output and location")
    fig.savefig(output, dpi=200)
    plt.close(fig)


def main():
    print("--- EXPERIMENT 003: PV LOCATION AND CAPACITY ---")
    reference = regression_check()
    print("Reference regression checks passed.")
    df = run_sweep()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([reference]).to_csv(OUTPUT / "reference_case.csv", index=False)
    df.to_csv(OUTPUT / "pv_sweep.csv", index=False)
    make_plot(df, OUTPUT / "pv_sweep.png")
    cols = [
        "placement",
        "pv_kw",
        "grid_kw",
        "min_vm_pu",
        "max_vm_pu",
        "max_line_pct",
        "trafo_pct",
        "loss_kw",
        "feasible",
    ]
    print("\n--- EQUAL OUTPUT COMPARISON: 60 kW ---")
    print(df.loc[np.isclose(df.pv_kw, 60), cols].round(5).to_string(index=False))
    print("\n--- HIGHEST TESTED FEASIBLE PV OUTPUT ---")
    for name, group in df.groupby("placement", sort=False):
        feasible = group.loc[group.feasible, "pv_kw"]
        print(
            f"{name}: {feasible.max():.0f} kW"
            if not feasible.empty
            else f"{name}: no feasible sampled case"
        )
    print(f"\nValidated {len(df)} sweep cases; feasible: {df.feasible.sum()}")
    print(f"Grid-export cases: {df.grid_export.sum()}")
    print(f"Maximum active balance error: {df.p_error_kw.abs().max():.9f} kW")
    print(f"Maximum reactive balance error: {df.q_error_kvar.abs().max():.9f} kvar")
    print(f"Outputs: {OUTPUT}")


if __name__ == "__main__":
    main()
