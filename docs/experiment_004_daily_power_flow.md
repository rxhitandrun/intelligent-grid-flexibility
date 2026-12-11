# Experiment 004: 24-hour AC power flow with residential demand and PV

**Date:** 11 December 2026

## Research question

How do daily changes in residential demand and PV output, and the spatial allocation of PV, affect voltage, thermal loading, energy losses and the timing of network flexibility requirements?

## Methodology

The validated synthetic 11 kV/400 V radial feeder from Experiments 002–003 was reused: a 400 kVA transformer, three 100 m NAYY 4x150 SE cables and three residential groups with 50 kW peak demand each at 0.95 lagging power factor. The external grid voltage is fixed at 1.0 p.u. PV operates at unity power factor. Balanced Newton–Raphson AC power flow was solved separately for each of 24 hourly average operating points using pandapower 3.5.6. Each point represents one hour; this is quasi-static time-series analysis, not a dynamic simulation.

The synthetic demand and PV multipliers are defined in `daily_power_flow.py` and exported in `profiles.csv`. Demand peaks at 19:00 (150 kW); PV peaks at 12:00, when demand is 72 kW. All groups share the same load shape; all PV installations share the same generation shape. Four scenarios were evaluated (96 hourly power flows):

| Scenario | PV at A (kW) | PV at B (kW) | PV at C (kW) |
|---|---:|---:|---:|
| No PV | 0 | 0 | 0 |
| 60 kW B+C | 0 | 30 | 30 |
| 240 kW C | 0 | 0 | 240 |
| 240 kW distributed | 80 | 80 | 80 |

PV values are assumed peak AC output, not measured installed capacities. All scenarios use the same underlying demand. Illustrative operating limits are 0.95–1.05 p.u. for bus voltages and 100% for line and transformer loading.

## Daily energy results

| Metric (kWh) | No PV | 60 kW B+C | 240 kW C | 240 kW distributed |
|---|---:|---:|---:|---:|
| Demand | 2112.000 | 2112.000 | 2112.000 | 2112.000 |
| PV generation | 0.000 | 370.800 | 1483.200 | 1483.200 |
| Grid import | 2187.945 | 1805.211 | 1388.722 | 1389.227 |
| Grid export | 0.000 | 0.000 | 654.869 | 684.507 |
| Network losses | 75.945 | 64.011 | 105.053 | 75.920 |

Import and export are accumulated separately from the signed external-grid active power. Hourly power is integrated with a one-hour interval. The daily active-energy balance is import + PV = demand + export + losses. The 60 kW case reduces daily losses by 15.71% relative to no PV. At equal 240 kW peak output, distributing PV reduces daily losses by 29.133 kWh (27.73%) relative to concentration at C. The distributed case exports 29.638 kWh more but imports 0.505 kWh more; its net grid energy import is 29.133 kWh lower, consistent with the avoided losses.

## Network operating limits

| Metric | No PV | 60 kW B+C | 240 kW C | 240 kW distributed |
|---|---:|---:|---:|---:|
| Minimum voltage (p.u.) | 0.9447 | 0.9447 | 0.9447 | 0.9447 |
| Maximum voltage (p.u.) | 1.0000 | 1.0000 | 1.0679 | 1.0411 |
| Maximum line loading (%) | 88.3963 | 88.3963 | 108.1974 | 88.3963 |
| Maximum transformer loading (%) | 41.6752 | 41.6752 | 41.6752 | 41.6752 |
| Feasible hourly intervals | 21 | 21 | 19 | 21 |
| Any violation (h) | 3 | 3 | 5 | 3 |
| Undervoltage (h) | 3 | 3 | 2 | 3 |
| Overvoltage (h) | 0 | 0 | 3 | 0 |
| Cable overload (h) | 0 | 0 | 2 | 0 |
| Transformer overload (h) | 0 | 0 | 0 | 0 |
| Grid export (h) | 0 | 0 | 7 | 7 |

Hours denote the beginning of one-hour intervals. Simultaneous violations count only once in the total violation duration.

- No PV, 60 kW B+C and 240 kW distributed: undervoltage in intervals beginning 18:00, 19:00 and 20:00.
- 240 kW C: overvoltage at 11:00, 12:00 and 13:00, with simultaneous cable overload at 12:00 and 13:00; undervoltage at 19:00 and 20:00.
- At 12:00, 240 kW C produces 240 kW against 72 kW demand, with 153.81122 kW exported, maximum voltage 1.06793 p.u. and maximum cable loading 108.19743%. This is an infeasible unconstrained reference operating point, not a permissible dispatch recommendation.
- At 19:00, all scenarios have zero PV and 150 kW demand. Grid import is 157.04079 kW and minimum voltage is 0.944660 p.u. (approximately 377.86 V on the 400 V base).

## Validation

The local run passed the Experiment 002 regression and all hourly checks, including connectivity, component counts, specified demand and PV allocation, finite results and active/reactive power balance. Additional checks verified consistency with the Experiment 003 zero-PV peak-demand case, matching night-time results, unique scenario-hour rows, equal PV generation profiles for the two 240 kW cases and consistent constraint flags. Daily energy balance and input-energy totals were checked separately.

- Validated hourly power flows: 96; feasible hourly operating points: 82; infeasible: 14.
- Maximum absolute hourly active balance error: 0.000001516 kW.
- Maximum absolute hourly reactive balance error: 0.000000688 kvar.
- Maximum absolute daily energy balance error: 0.000003295 kWh.

The reported results are from the local execution on 11 December 2026. Numerical consistency does not establish real-world model accuracy.

## Discussion and next experiment

Concentrated generation at the feeder end reduces upstream transfers at moderate output but can create substantial reverse transfers at high output and low local demand. Distributed generation at equal total output avoids the sampled midday violations and lowers network losses. Neither configuration eliminates the common evening voltage deficit when solar output is zero. These findings motivate temporally and spatially coordinated flexibility. A battery could absorb surplus during midday and discharge during the evening; the effectiveness, required rating, energy capacity, efficiency, state-of-charge trajectory and location must be tested rather than assumed. EV charging may also be shifted to suitable hours subject to user requirements.

## Limitations

The feeder, PV and demand profiles are synthetic and represent one illustrative day. Identical load profiles omit household diversity; identical PV profiles omit spatial irradiance variation. Hourly average snapshots cannot resolve sub-hourly excursions, unbalance, transient or frequency behaviour. No storage, EVs, demand response, tap control, inverter reactive-power control or curtailment is scheduled. Infeasible operating points are retained to identify constraints and their energy flows are included in the reported unconstrained daily totals. These results do not establish statutory compliance, annual hosting capacity or actual savings. Further sensitivity tests, benchmarks and measured profiles are needed for external validation.

## Reproduction

From the repository root, with the existing environment activated:

```bash
python daily_power_flow.py
```

The script imports `pv_location_study.py` and writes `results/experiment_004/` containing `profiles.csv`, `hourly_results.csv`, `daily_summary.csv`, `violations.csv`, `profiles.png` and `daily_power_flow.png`.

![Synthetic hourly demand and PV profiles](../results/experiment_004/profiles.png)

![Hourly AC power flow results](../results/experiment_004/daily_power_flow.png)
