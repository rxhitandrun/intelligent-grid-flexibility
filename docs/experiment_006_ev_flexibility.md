# Experiment 006: EV charging flexibility

## Research objective
Quantify the effect of shifting flexible demand on daily network constraints while preserving the defined consumer service.

## Method
The existing synthetic 11 kV/400 V radial feeder uses the Experiment 004 240 kW PV-at-C profile and 2,112 kWh daily background demand. Background demand excludes the newly modelled EVs and heat pumps. No stationary battery is active, so this is an isolated technology comparison. Added devices operate at unity power factor.

At each bus, four identical 60 kWh EVs arrive at 09:00 and leave at 16:00; another four arrive at 17:00 and leave at 24:00. Each has a 7 kW unidirectional charger, 95% charging efficiency, and moves from 50% to 70% SOC. Immediate charging uses maximum available power until its energy requirement is met. Flexible charging uses bounded valley filling of gross feeder net demand divided by three, including immediate charging from non-participants. Participation is 0%, 50%, or 100%. All charging cases deliver 288 kWh to EV batteries (303.158 kWh AC input), with no V2G. Each cohort remains within its connection window.

Scheduling uses perfect knowledge of the synthetic day and a system-level proxy, not explicit AC network constraints. Every hourly schedule is checked using pandapower Newton–Raphson AC power flow. Limits: 0.95–1.05 p.u. and 100% line/transformer loading.

## Results
| scenario | added_kwh | import_kwh | export_kwh | network_loss_kwh | peak_import_kw | min_vm_pu | max_vm_pu | max_line_pct | violation_h |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| No added device | 0 | 1388.7 | 654.87 | 105.05 | 157.04 | 0.94466 | 1.0679 | 108.2 | 5 |
| Immediate EV | 303.16 | 1631.8 | 585.45 | 114.4 | 214.65 | 0.92911 | 1.0679 | 118.09 | 7 |
| 50% flexible EV | 303.16 | 1586.4 | 548.42 | 106.05 | 177.5 | 0.94013 | 1.0574 | 102.2 | 6 |
| 100% flexible EV | 303.16 | 1548.1 | 514.11 | 102.01 | 157.04 | 0.94466 | 1.052 | 99.107 | 4 |

### Device service and timing
| scenario | ev_battery_gain_kwh | ev_conversion_loss_kwh | midday_added_kwh | evening_added_kwh |
| --- | --- | --- | --- | --- |
| No added device | 0 | 0 | 0 | 0 |
| Immediate EV | 288 | 15.158 | 0 | 67.579 |
| 50% flexible EV | 288 | 15.158 | 75.789 | 33.789 |
| 100% flexible EV | 288 | 15.158 | 139.18 | 0 |

Relative to Immediate EV, 100% flexible EV changes peak import by -57.606 kW, network losses by -12.390 kWh, evening added demand by -67.579 kWh and violation duration by -3 h.

Negative grid power represents export. No-device cases isolate the effect of adding new demand; EV scenarios provide identical delivered battery energy. Heated scenarios meet their specified comfort constraints, but temperature trajectories and delivered heat can differ. Violations are recorded, not discarded; energy totals include all sampled operating points. A lower export or import total is not necessarily a better outcome when demand differs.

## Validation
- 96 main hourly AC cases, plus prior reference checks.
- Experiment 002 and 004 regression, connectivity, P/Q residuals, device constraints and daily energy balance.
- Maximum absolute hourly P residual: 0.000001516 kW.
- Maximum absolute hourly Q residual: 0.000000688 kvar.
- Maximum absolute daily AC energy residual: 0.000004450 kWh.

## Limitations
All data are synthetic; no measurement or external benchmark validation. The schedules are not network-constrained, stochastic, real-time or economically optimal. Hourly balanced AC snapshots omit phase imbalance and sub-hourly effects. Identical vehicle sessions, continuous aggregate power, no individual diversity, charger standby losses, battery ageing, transport uncertainty or V2G.

## Reproduce
`python flexible_demand_study.py --study ev`

Outputs: `results/experiment_006/` (hourly, daily, violation and device CSVs, figures).

![Network results](../results/experiment_006/network_results.png)

![Device schedule](../results/experiment_006/device_schedule.png)

## Method references
- [pandapower 3.5.6 load element](https://pandapower.readthedocs.io/en/v3.5.6/elements/load.html).
- [Electric Vehicle Charging in Smart Grid: Optimality and Valley-Filling Algorithms](https://repository.sutd.edu.sg/esploro/outputs/journalArticle/Electric-Vehicle-Charging-in-Smart-Grid/9911048809846), background on valley filling; not a reproduction of that paper.
