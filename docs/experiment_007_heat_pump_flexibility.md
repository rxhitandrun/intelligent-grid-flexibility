# Experiment 007: Heat pump flexibility

## Research objective
Quantify the effect of shifting flexible demand on daily network constraints while preserving the defined consumer service.

## Method
The existing synthetic 11 kV/400 V radial feeder uses the Experiment 004 240 kW PV-at-C profile and 2,112 kWh daily background demand. Background demand excludes the newly modelled EVs and heat pumps. No stationary battery is active, so this is an isolated technology comparison. Added devices operate at unity power factor.

Each residential bus has an identical equivalent heated building group, with thermal conductance 1.5 kW/K, capacitance 12 kWh/K and 12 kW electrical heat pump limit. The exact discrete first-order RC model is T_next = a*T + (1-a)*Tout + (1-a)*COP*P/UA, with a=exp(-UA*dt/C). Synthetic outdoor temperature varies from 4–10°C; COP=clip(2.5+0.08*(Tout-2),2,4). The reference holds 21°C. Linear programs minimise electrical energy (unit weights) or a synthetic weighted-energy objective with weights 1–3 increasing with gross net demand. Comfort is 20–22°C or 20.5–21.5°C. All heated cases start and finish at 21°C. Constant hourly inputs make temperature monotonic within each interval, so endpoint limits also bound the continuous interval in this RC model.

Scheduling uses perfect knowledge of the synthetic day and a system-level proxy, not explicit AC network constraints. Every hourly schedule is checked using pandapower Newton–Raphson AC power flow. Limits: 0.95–1.05 p.u. and 100% line/transformer loading.

## Results
| scenario | added_kwh | import_kwh | export_kwh | network_loss_kwh | peak_import_kw | min_vm_pu | max_vm_pu | max_line_pct | violation_h |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| No added device | 0 | 1388.7 | 654.87 | 105.05 | 157.04 | 0.94466 | 1.0679 | 108.2 | 5 |
| Fixed 21 C | 564.7 | 1866.7 | 554.79 | 118.4 | 185.59 | 0.93621 | 1.064 | 105.96 | 6 |
| Energy only 20-22 C | 528.59 | 1838.2 | 563.03 | 117.79 | 183.8 | 0.93674 | 1.0644 | 106.16 | 6 |
| Flexible 20.5-21.5 C | 552.65 | 1842.5 | 544.84 | 116.16 | 184.69 | 0.93648 | 1.0642 | 106.06 | 6 |
| Flexible 20-22 C | 541.14 | 1818.6 | 534.55 | 114.11 | 183.8 | 0.93674 | 1.0636 | 105.72 | 5 |

### Device service and timing
| scenario | thermal_delivered_kwh | thermal_loss_kwh | min_indoor_c | max_indoor_c | final_indoor_c | midday_added_kwh | evening_added_kwh |
| --- | --- | --- | --- | --- | --- | --- | --- |
| No added device | nan | nan | nan | nan | nan | 0 | 0 |
| Fixed 21 C | 1588.5 | 1588.5 | 21 | 21 | 21 | 49.176 | 76.491 |
| Energy only 20-22 C | 1486 | 1486 | 20 | 21 | 21 | 44.839 | 71.61 |
| Flexible 20.5-21.5 C | 1559.2 | 1559.2 | 20.5 | 21.5 | 21 | 59.204 | 62.066 |
| Flexible 20-22 C | 1531.5 | 1531.5 | 20 | 22 | 21 | 69.595 | 49.27 |

Relative to Fixed 21 C, Flexible 20-22 C changes peak import by -1.797 kW, network losses by -4.291 kWh, evening added demand by -27.221 kWh and violation duration by -1 h. At the same 20–22°C comfort bounds, weighted scheduling versus energy-only scheduling changes heat-pump input by +12.551 kWh, evening input by -22.340 kWh, network losses by -3.680 kWh and violation duration by -1 h. These are different temperature trajectories, not identical heat service.

Negative grid power represents export. No-device cases isolate the effect of adding new demand; EV scenarios provide identical delivered battery energy. Heated scenarios meet their specified comfort constraints, but temperature trajectories and delivered heat can differ. Violations are recorded, not discarded; energy totals include all sampled operating points. A lower export or import total is not necessarily a better outcome when demand differs.

## Validation
- 120 main hourly AC cases, plus prior reference checks.
- Experiment 002 and 004 regression, connectivity, P/Q residuals, device constraints and daily energy balance.
- Maximum absolute hourly P residual: 0.000001516 kW.
- Maximum absolute hourly Q residual: 0.000000688 kvar.
- Maximum absolute daily AC energy residual: 0.000003295 kWh.

## Limitations
All data are synthetic; no measurement or external benchmark validation. The schedules are not network-constrained, stochastic, real-time or economically optimal. Hourly balanced AC snapshots omit phase imbalance and sub-hourly effects. Identical single-zone equivalent buildings, simple COP curve, no internal/solar heat gains, hot water, compressor cycling, defrost or building-specific calibration. Flexible temperature bands change heat demand; energy-only comparison helps separate comfort relaxation from shifting.

## Reproduce
`python flexible_demand_study.py --study heat`

Outputs: `results/experiment_007/` (hourly, daily, violation and device CSVs, figures).

![Network results](../results/experiment_007/network_results.png)

![Device schedule](../results/experiment_007/device_schedule.png)

## Method references
- [pandapower 3.5.6 load element](https://pandapower.readthedocs.io/en/v3.5.6/elements/load.html).
- [Assessment of the thermal energy flexibility of residential buildings with heat pumps under various electric tariff designs](https://www.sciencedirect.com/science/article/pii/S0378778823004875), background on RC models and scheduling; not a reproduction of that paper.
