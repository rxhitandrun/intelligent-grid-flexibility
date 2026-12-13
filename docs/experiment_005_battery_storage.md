# Experiment 005: Battery energy storage, placement and sizing

## Research question
Can a time-coupled battery schedule reduce midday PV export constraints and evening undervoltage on the Experiment 004 feeder?

## Method
The existing synthetic 11 kV/400 V balanced radial feeder and original 24-hour profiles are unchanged. PV is concentrated at C (240 kW peak). A no-battery baseline is compared with nine combinations of 30/60/90 kW converter rating and 90/180/300 kWh nominal energy at C, plus 90 kW/300 kWh at A and B. All ratings are illustrative. Charging is positive in pandapower's storage convention. The battery is modelled as a fixed-P, zero-Q storage element. The state equation is E(t+1) = E(t) + 0.95 Pcharge dt - Pdischarge dt / 0.95. Initial and terminal SOC are both 20%, allowed SOC is 20–90%, and hourly charge/discharge cannot exceed the converter rating. Fixed charging windows 11–13 and discharging windows 18–20 (hours beginning) are based on Experiment 004; setpoints are sized to respect energy headroom, gross PV surplus, converter rating and terminal energy. No simultaneous charge/discharge. This is a deterministic rule-based dispatch, not optimal power flow or a real-time controller. No PV curtailment or reactive support is used.

## Results
| scenario | charge_kwh | discharge_kwh | network_loss_kwh | battery_loss_kwh | import_kwh | export_kwh | min_vm_pu | max_vm_pu | max_line_pct | violation_h |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| No battery | 0.0000 | 0.0000 | 105.0529 | 0.0000 | 1388.7220 | 654.8691 | 0.9447 | 1.0679 | 108.1974 | 5.0000 |
| C 30 kW / 90 kWh | 66.3158 | 59.8500 | 92.6384 | 6.4658 | 1323.9488 | 596.0445 | 0.9538 | 1.0601 | 97.8616 | 2.0000 |
| C 30 kW / 180 kWh | 90.0000 | 81.2250 | 88.7163 | 8.7750 | 1301.1163 | 574.8250 | 0.9570 | 1.0572 | 94.1362 | 2.0000 |
| C 30 kW / 300 kWh | 90.0000 | 81.2250 | 88.7163 | 8.7750 | 1301.1163 | 574.8250 | 0.9570 | 1.0572 | 94.1362 | 2.0000 |
| C 60 kW / 90 kWh | 66.3158 | 59.8500 | 92.6384 | 6.4658 | 1323.9488 | 596.0445 | 0.9538 | 1.0601 | 97.8616 | 2.0000 |
| C 60 kW / 180 kWh | 132.6316 | 119.7000 | 82.3280 | 12.9316 | 1260.4018 | 536.3422 | 0.9573 | 1.0520 | 87.3843 | 1.0000 |
| C 60 kW / 300 kWh | 180.0000 | 162.4500 | 76.2349 | 17.5500 | 1215.7240 | 493.1391 | 0.9573 | 1.0497 | 85.1509 | 0.0000 |
| C 90 kW / 90 kWh | 66.3158 | 59.8500 | 92.6384 | 6.4658 | 1323.9488 | 596.0445 | 0.9538 | 1.0601 | 97.8616 | 2.0000 |
| C 90 kW / 180 kWh | 132.6316 | 119.7000 | 82.3280 | 12.9316 | 1260.4018 | 536.3422 | 0.9573 | 1.0520 | 87.3843 | 1.0000 |
| C 90 kW / 300 kWh | 221.0526 | 199.5000 | 71.8043 | 21.5526 | 1177.4635 | 455.3066 | 0.9573 | 1.0497 | 85.1509 | 0.0000 |
| A 90 kW / 300 kWh | 221.0526 | 199.5000 | 91.0884 | 21.5526 | 1181.7262 | 440.2851 | 0.9559 | 1.0575 | 109.2662 | 2.0000 |
| B 90 kW / 300 kWh | 221.0526 | 199.5000 | 80.6911 | 21.5526 | 1178.1927 | 447.1490 | 0.9573 | 1.0497 | 110.1425 | 2.0000 |

Fully feasible sampled configurations: C 60 kW / 300 kWh, C 90 kW / 300 kWh. These are sampled configurations under a single schedule and day, not an economically optimal or guaranteed minimum battery size. Infeasible cases are retained for analysis. Equal-rating placement cases have identical battery energy trajectories; their electrical outcomes can differ because of feeder impedance. Charging/discharging losses must be included separately from cable and transformer losses.

## Validation
The original five-bus regression and the 24-hour 240 kW C baseline were reproduced. All 288 main hourly AC cases passed component, finite-result, load, PV, storage and P/Q balance checks. State continuity, power and energy constraints, non-simultaneity and cyclic terminal energy were checked for each battery configuration. Maximum hourly P residual: 1.51575497e-06 kW. Maximum hourly Q residual: 6.87517382e-07 kvar. Maximum daily whole-system residual: 3.29492673e-06 kWh. Constraint violations are assessed separately using 0.95–1.05 p.u. and 100% equipment loading.

## Limitations
Single synthetic day with identical residential demand shapes; balanced steady-state hourly snapshots; fixed grid voltage; no degradation, standby losses, inverter Q capability, power electronics dynamics, electricity prices, battery capital costs or uncertainty. The rule uses known profiles and previously identified problem hours, not real-time measurement feedback. Network feasibility applies only to sampled hours. No claim of real-world storage sizing or service deliverability.

## Reproduction
Run `python battery_storage_study.py` beside the previous scripts in the pinned project environment. Results: `results/experiment_005/`. See the [pandapower storage element documentation](https://pandapower.readthedocs.io/en/v3.5.1/elements/storage.html) for the sign convention and external SOC update.

![Battery placement](../results/experiment_005/battery_placement.png)

![Battery sizing](../results/experiment_005/battery_sizing.png)
