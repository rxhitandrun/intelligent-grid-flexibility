# Experiment 008 — Coordinated DER scheduling

AC feasible at all sampled hours

## Method
Reuse the synthetic five-bus feeder, 240 kW PV at C, 24 EVs, three RC building groups and a 60 kW / 300 kWh battery at C. Compare no added devices, immediate EV/fixed heating with idle storage, independently scheduled resources, joint scheduling without network constraints, and joint network-aware scheduling. The battery uses the same exclusive charge/discharge windows as Experiment 005; EV availability and departure energy, 20–22 C thermal comfort, cyclic temperature and battery SOC are enforced. Hourly AC finite differences approximate grid P, four LV voltages, three cable loadings and transformer loading as functions of three nodal active power changes. The network-aware LP first minimises common constraint slack, then the illustrative objective import + 0.25 export + 3 peak import + 0.02 battery throughput. This is a synthetic weighting, not a tariff. Local trust regions and repeated AC checks are used. Internal targets are 0.9505–1.0495 pu and 99.5% loading; actual feasibility uses 0.95–1.05 pu and 100%. PV is not curtailed. All flexible devices operate at unity power factor.

## Actual AC results
| scenario | peak_import_kw | min_vm_pu | max_vm_pu | max_line_pct | violation_h | import_kwh | export_kwh | network_plus_battery_loss_kwh | ac_objective |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| No added devices | 157.0408 | 0.9447 | 1.0679 | 108.1974 | 5 | 1388.7220 | 654.8691 | 105.0529 | 2023.5616 |
| Uncontrolled devices | 241.4050 | 0.9211 | 1.0640 | 132.2567 | 7 | 2132.9167 | 505.0646 | 131.1908 | 2983.3980 |
| Independent flexibility | 171.9290 | 0.9459 | 1.0421 | 92.6612 | 3 | 1805.4907 | 225.1565 | 107.2350 | 2384.4157 |
| Joint without network limits | 138.9658 | 0.9525 | 1.0453 | 82.5836 | 0 | 1802.2939 | 215.2874 | 106.2452 | 2279.8621 |
| Network-aware coordinated | 138.9658 | 0.9525 | 1.0453 | 82.5836 | 0 | 1802.2939 | 215.2874 | 106.2452 | 2279.8621 |

## Interpretation and limits
The joint schedule without explicit network limits was also AC feasible. No additional feasibility benefit from explicit limits is demonstrated for this day. Independent flexibility had 3 violation hours; the network-aware result had 0. 

The no-device case is contextual, not an equal-service comparator. The fixed-temperature case supplies a different thermal comfort trajectory; all flexible cases share identical admissible comfort limits and EV service. The LP does not establish global AC optimality; nonzero violations must be reported, and sampled feasibility does not imply robustness to forecast errors. Synthetic data, fixed battery windows and a balanced steady-state network limit external validity. No real tariffs, degradation, inverter reactive control or sub-hour dynamics are modelled. The independently scheduled case is the principal comparator. See iteration_history.csv for predicted slack and actual AC violations.

![Network results](../results/experiment_008/network_results.png)

![Schedule](../results/experiment_008/coordinated_schedule.png)
