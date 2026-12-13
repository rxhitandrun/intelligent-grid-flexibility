"""Experiment 004: hourly AC power flow with synthetic demand and PV.
Run: python daily_power_flow.py (beside pv_location_study.py).
Every hour represents a constant average operating point for one hour.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from pv_location_study import (
    BUS_NAMES,
    P_LOAD_KW,
    V_MIN,
    V_MAX,
    LOADING_MAX,
    TOL,
    solve_case,
    check_close,
    regression_check,
)
import matplotlib.pyplot as plt

DT_H = 1.0
HOURS = np.arange(24)
# Multipliers of the 50 kW peak per residential group.
LOAD = np.array(
    [
        0.36,
        0.32,
        0.30,
        0.30,
        0.32,
        0.40,
        0.55,
        0.75,
        0.85,
        0.68,
        0.55,
        0.50,
        0.48,
        0.48,
        0.50,
        0.55,
        0.65,
        0.82,
        0.95,
        1.00,
        0.94,
        0.78,
        0.60,
        0.45,
    ]
)
# Fractions of assumed peak AC PV output; not measured irradiance.
PV = np.array(
    [
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0.10,
        0.25,
        0.45,
        0.65,
        0.85,
        1.0,
        0.95,
        0.80,
        0.60,
        0.35,
        0.15,
        0.03,
        0,
        0,
        0,
        0,
        0,
    ]
)
CAPACITY = {
    "No PV": (0.0, 0.0, 0.0),
    "60 kW B+C": (0.0, 30.0, 30.0),
    "240 kW C": (0.0, 0.0, 240.0),
    "240 kW distributed": (80.0, 80.0, 80.0),
}
OUTPUT = Path(__file__).resolve().parent / "results" / "experiment_004"


def build_profiles():
    """Validate the assumed hourly inputs and expose them in a table."""
    for label, profile in [("Load", LOAD), ("PV", PV)]:
        if profile.shape != (24,) or not np.isfinite(profile).all():
            raise ValueError(f"{label}: expected 24 finite hourly values")
        if not ((profile >= 0) & (profile <= 1)).all():
            raise ValueError(f"{label}: factors must be between zero and one")
        check_close(profile.max(), 1.0, f"{label} peak factor")
    return pd.DataFrame(
        {
            "hour": HOURS,
            "load_factor": LOAD,
            "pv_factor": PV,
            "demand_kw": len(BUS_NAMES) * P_LOAD_KW * LOAD,
        }
    )


def run_day(profiles):
    """Run a fresh, validated AC power flow for each scenario and hour."""
    rows = []
    for scenario, capacities in CAPACITY.items():
        for point in profiles.itertuples(index=False):
            allocation = {bus: cap * point.pv_factor for bus, cap in zip(BUS_NAMES, capacities)}
            try:
                row = solve_case(allocation, load_scale=point.load_factor)
            except Exception as exc:
                raise RuntimeError(f"{scenario}, hour {point.hour:02d}: {exc}") from exc
            row.update(
                scenario=scenario,
                hour=int(point.hour),
                pv_capacity_kw=sum(capacities),
                load_factor=point.load_factor,
                pv_factor=point.pv_factor,
                duration_h=DT_H,
            )
            # Separate import/export; negative grid power means export.
            row["import_kw"] = max(row["grid_kw"], 0.0)
            row["export_kw"] = max(-row["grid_kw"], 0.0)
            row["undervoltage"] = row["min_vm_pu"] < V_MIN
            row["overvoltage"] = row["max_vm_pu"] > V_MAX
            row["line_overload"] = not row["line_ok"]
            row["trafo_overload"] = not row["trafo_ok"]
            row["voltage_deficit_pu"] = max(V_MIN - row["min_vm_pu"], 0.0)
            row["voltage_excess_pu"] = max(row["max_vm_pu"] - V_MAX, 0.0)
            row["line_excess_pct_points"] = max(row["max_line_pct"] - LOADING_MAX, 0.0)
            check_close(row["demand_kw"], point.demand_kw, "Hourly demand", TOL * 1000)
            check_close(row["pv_kw"], sum(allocation.values()), "Hourly PV", TOL * 1000)
            rows.append(row)
    return pd.DataFrame(rows)


def validate_day(df, profiles):
    if len(df) != len(CAPACITY) * 24 or df.duplicated(["scenario", "hour"]).any():
        raise AssertionError("Missing or duplicate hourly scenarios")
    cols = [
        "grid_kw",
        "loss_kw",
        "min_vm_pu",
        "max_vm_pu",
        "max_line_pct",
        "trafo_pct",
        "v_A_pu",
        "v_B_pu",
        "v_C_pu",
    ]
    baseline = df[df.scenario == "No PV"].set_index("hour")
    night = profiles.loc[profiles.pv_factor == 0, "hour"].tolist()
    for name, group in df.groupby("scenario", sort=False):
        group = group.set_index("hour").sort_index()
        if list(group.index) != list(HOURS):
            raise AssertionError(f"Missing hours: {name}")
        if not np.allclose(group.loc[night, cols], baseline.loc[night, cols], rtol=0, atol=1e-8):
            raise AssertionError(f"Night-time results differ: {name}")
        if not np.allclose(group.import_kw - group.export_kw, group.grid_kw, rtol=0, atol=1e-10):
            raise AssertionError(f"Grid sign split failed: {name}")
        expected_feasible = ~(
            group.undervoltage | group.overvoltage | group.line_overload | group.trafo_overload
        )
        if not expected_feasible.equals(group.feasible):
            raise AssertionError(f"Constraint flags disagree: {name}")
    a = df[df.scenario == "240 kW C"].sort_values("hour")
    b = df[df.scenario == "240 kW distributed"].sort_values("hour")
    if not np.allclose(a.pv_kw, b.pv_kw, rtol=0, atol=TOL * 1000):
        raise AssertionError("Equal-capacity PV profiles differ")
    # Compare the peak-demand, no-PV hour with Experiment 003's zero-PV case.
    peak = baseline.loc[int(np.argmax(LOAD))]
    check_close(peak.min_vm_pu, 0.944660, "No-PV peak voltage", 2e-6)
    check_close(peak.max_line_pct, 88.396270, "No-PV peak cable loading", 0.002)


def summarise(df, profiles):
    rows = []
    expected_demand = profiles.demand_kw.sum() * DT_H
    for scenario, group in df.groupby("scenario", sort=False):

        def energy(col):
            return float((group[col] * group.duration_h).sum())

        def duration(col):
            return float((group[col].astype(float) * group.duration_h).sum())

        demand = energy("demand_kw")
        pv = energy("pv_kw")
        imports, exports, losses = energy("import_kw"), energy("export_kw"), energy("loss_kw")
        residual = imports + pv - demand - exports - losses
        check_close(demand, expected_demand, "Daily demand", 24 * TOL * 1000)
        check_close(
            pv, sum(CAPACITY[scenario]) * PV.sum() * DT_H, "Daily PV energy", 24 * TOL * 1000
        )
        check_close(residual, 0.0, "Daily energy balance", 24 * TOL * 1000 * DT_H)
        rows.append(
            dict(
                scenario=scenario,
                demand_kwh=demand,
                pv_kwh=pv,
                import_kwh=imports,
                export_kwh=exports,
                loss_kwh=losses,
                energy_error_kwh=residual,
                peak_import_kw=group.import_kw.max(),
                peak_export_kw=group.export_kw.max(),
                min_vm_pu=group.min_vm_pu.min(),
                max_vm_pu=group.max_vm_pu.max(),
                max_line_pct=group.max_line_pct.max(),
                max_trafo_pct=group.trafo_pct.max(),
                feasible_h=duration("feasible"),
                violation_h=24 * DT_H - duration("feasible"),
                undervoltage_h=duration("undervoltage"),
                overvoltage_h=duration("overvoltage"),
                line_overload_h=duration("line_overload"),
                trafo_overload_h=duration("trafo_overload"),
                worst_voltage_deficit_pu=group.voltage_deficit_pu.max(),
                worst_voltage_excess_pu=group.voltage_excess_pu.max(),
                worst_line_excess_pct_points=group.line_excess_pct_points.max(),
                export_h=duration("grid_export"),
            )
        )
    return pd.DataFrame(rows)


def plot_profiles(profiles, output):
    fig, ax = plt.subplots(figsize=(9, 4), constrained_layout=True)
    ax.plot(profiles.hour, profiles.demand_kw, marker="o", label="Residential demand")
    for scenario in ("60 kW B+C", "240 kW C"):
        ax.plot(
            profiles.hour,
            sum(CAPACITY[scenario]) * profiles.pv_factor,
            marker=".",
            label=f"PV: {sum(CAPACITY[scenario]):.0f} kW peak",
        )
    ax.set(
        xlabel="Hour beginning",
        ylabel="Hourly average power (kW)",
        title="Synthetic demand and available PV output",
    )
    ax.set_xticks(range(0, 24, 2))
    ax.grid(alpha=0.25)
    ax.legend()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def plot_results(df, output):
    fig, axes = plt.subplots(3, 2, figsize=(12, 10), constrained_layout=True)
    fields = [
        ("grid_kw", "Grid power (kW; negative = export)"),
        ("min_vm_pu", "Minimum voltage (p.u.)"),
        ("max_vm_pu", "Maximum voltage (p.u.)"),
        ("max_line_pct", "Maximum cable loading (%)"),
        ("loss_kw", "Network losses (kW)"),
        ("trafo_pct", "Transformer loading (%)"),
    ]
    for scenario, group in df.groupby("scenario", sort=False):
        for ax, (field, _) in zip(axes.flat, fields):
            ax.plot(group.hour, group[field], marker=".", label=scenario)
    for ax, (_, label) in zip(axes.flat, fields):
        ax.set(xlabel="Hour beginning", ylabel=label)
        ax.set_xticks(range(0, 24, 3))
        ax.grid(alpha=0.25)
    for ax, limit in [
        (axes[0, 0], 0),
        (axes[0, 1], V_MIN),
        (axes[1, 0], V_MAX),
        (axes[1, 1], LOADING_MAX),
        (axes[2, 1], LOADING_MAX),
    ]:
        ax.axhline(limit, color="black", linestyle="--", linewidth=1)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle("Experiment 004: hourly AC power flow — synthetic radial feeder")
    fig.savefig(output, dpi=180)
    plt.close(fig)


def main():
    print("--- EXPERIMENT 004: 24-HOUR AC POWER FLOW ---")
    regression_check()
    print("Experiment 002 reference regression passed.")
    profiles = build_profiles()
    df = run_day(profiles)
    validate_day(df, profiles)
    summary = summarise(df, profiles)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    profiles.to_csv(OUTPUT / "profiles.csv", index=False)
    df.to_csv(OUTPUT / "hourly_results.csv", index=False)
    summary.to_csv(OUTPUT / "daily_summary.csv", index=False)
    violations = df.loc[
        ~df.feasible,
        [
            "scenario",
            "hour",
            "demand_kw",
            "pv_kw",
            "grid_kw",
            "min_vm_pu",
            "max_vm_pu",
            "max_line_pct",
            "trafo_pct",
            "undervoltage",
            "overvoltage",
            "line_overload",
            "trafo_overload",
        ],
    ]
    violations.to_csv(OUTPUT / "violations.csv", index=False)
    plot_profiles(profiles, OUTPUT / "profiles.png")
    plot_results(df, OUTPUT / "daily_power_flow.png")
    print("\n--- DAILY ENERGY (kWh) ---")
    print(
        summary[["scenario", "demand_kwh", "pv_kwh", "import_kwh", "export_kwh", "loss_kwh"]]
        .round(3)
        .to_string(index=False)
    )
    print("\n--- DAILY OPERATING LIMITS ---")
    print(
        summary[
            [
                "scenario",
                "min_vm_pu",
                "max_vm_pu",
                "max_line_pct",
                "max_trafo_pct",
                "feasible_h",
                "violation_h",
                "undervoltage_h",
                "overvoltage_h",
                "line_overload_h",
                "trafo_overload_h",
                "export_h",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
    print("\n--- VIOLATED HOURS ---")
    print(violations.round(5).to_string(index=False) if len(violations) else "None")
    print(f"\nValidated {len(df)} hourly power flows.")
    print(f"Maximum hourly active balance error: {df.p_error_kw.abs().max():.9f} kW")
    print(f"Maximum hourly reactive balance error: {df.q_error_kvar.abs().max():.9f} kvar")
    print(f"Maximum daily energy balance error: {summary.energy_error_kwh.abs().max():.9f} kWh")
    print(f"Outputs: {OUTPUT}")


if __name__ == "__main__":
    main()
