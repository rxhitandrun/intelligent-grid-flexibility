# Experiment 009 — SimBench benchmark and coordinated DER scheduling

## Research question
Can the coordinated flexibility methodology of Experiment 008 transfer to a standard distribution-network benchmark, and does explicit network-aware scheduling add a demonstrable benefit under the selected operating conditions?

## Reproduction
Run `benchmark_native_study.py` in the repository's virtual environment (Python 3.14.7, pandapower 3.5.6, SimBench 1.6.3 for the reported runs):

```bash
python benchmark_native_study.py --day-index 0
python benchmark_native_study.py --day-index 33
python benchmark_native_study.py --day-index 33 --der
```

The native study requires no external profile or weather downloads. Results are in `results/experiment_009/day_000_baseline/`, `day_033_baseline/` and `day_033_der/`. Preserve their provenance JSON files, native inventories, quarter-hourly results, summaries, violations, iteration history and device schedule where applicable. Reported numerical results below come from the author's successful local runs; table values are rounded. SimBench bundled network and profiles are ODbL 1.0; see https://simbench.de/en/ and https://simbench.readthedocs.io/.

## Network, profiles and study-day selection
The unmodified native `1-LV-rural1--0-sw` model contains 15 buses, 13 lines, one transformer, 13 loads, four PV generators, 28 switches and one external grid. Three H0 load elements represent residential profiles; ten other loads use L1/L2 profiles. The native PV ratings total 160.381 kW. Annual native profile generation is approximately 104,078.98 kWh across 35,136 quarter-hourly records (366 days of 96 records when grouped by position); 350 such blocks exceed 0.01 kWh PV energy and 16 do not. Some blocks start at 01:00, so positional blocks should not all be described as local calendar days.

The first day (1 January 2016, index 0) has zero native PV generation. The primary day (3 February 2016, index 33) was selected before the DER comparison as the positive-PV, regular midnight-aligned 96-record block closest to the median annual block PV energy (255.629361 kWh). It yields 255.314250 kWh. There were 134 eligible blocks, and index 33 was selected by the implemented sort on distance and index. This is representative of median block PV energy, not necessarily demand, season or network stress. Different demand levels prevent attribution of differences between these two days solely to solar generation.

## AC solver and scheduling method
A flat-start Newton–Raphson solve initially failed. The benchmark transformer has a native 150-degree phase shift. The successful configuration uses DC initialisation, explicitly enabled voltage angles, a 30-iteration limit, connectivity checks and nonlinear AC Newton–Raphson (`numba=False`). Both initialisation and iteration cap changed; their separate effects were not isolated. No physical network modifications were made to resolve convergence.

The pilot adds six EVs at three H0 buses (one EV in each 09:00–16:00 and 17:00–24:00 cohort per bus), with 7 kW chargers, 95% charging efficiency and 12 kWh required battery gain per EV. Three equivalent building groups have 3 kW heat pumps, thermal conductance 0.375 kW/K and thermal capacitance 3 kWh/K each. The thermal model uses illustrative outdoor temperatures inherited from Experiment 008, a bounded illustrative COP, 20–22°C comfort and 21°C initial/final temperatures. Fixed heating holds 21°C. A 15 kW / 75 kWh battery has 95% charge and discharge efficiencies, 20–90% SOC limits, 20% initial/final SOC and disjoint charging (11–14) and discharging (18–21) windows. Device ratings are provisional research assumptions. The code selects three H0 buses by rated load, with the battery at the third selected bus. The final audit confirms DER buses 7, 10 and 12 (sorted IDs). The ordered bus list in `provenance.json` identifies the battery bus; the sorted audit alone does not establish its identity. Flexible device reactive power is zero.

Compare native baseline, uncontrolled devices, independent flexibility, joint scheduling without network limits, and network-aware coordinated scheduling. Hourly mean native operating points are used to derive local AC sensitivities to nodal active power; the joint LP minimises a weighted proxy of import energy, export energy (0.25), peak import (3) and battery throughput (0.02). These weights are illustrative, not tariffs. Network-aware scheduling first minimises constraint slack, then the weighted objective. Three sequential iterations are evaluated and the best candidate retained. Final schedules are assessed with 96 quarter-hourly nonlinear AC solutions each; this does not prove continuous-time feasibility or global AC optimality. Research thresholds are 0.95–1.05 pu and 100% equipment loading.

## Actual baseline results
| Metric | Day 0 | Day 33 |
|---|---:|---:|
| Native demand (kWh) | 801.764208 | 483.186465 |
| Native PV (kWh) | 0 | 255.314250 |
| Grid import (kWh) | 817.744393 | 342.738143 |
| Grid export (kWh) | 0 | 101.713771 |
| Network losses (kWh) | 15.980185 | 13.152156 |
| Peak import (kW) | 75.603171 | 40.221922 |
| Peak export (kW) | 0 | 28.570222 |
| Min voltage (pu) | 1.006932 | 1.014561 |
| Max voltage (pu) | 1.025000 | 1.025680 |
| Max line loading (%) | 20.086785 | 13.519793 |
| Max transformer loading (%) | 47.264473 | 25.696278 |
| Violating quarters | 0 | 0 |
| Converged quarters | 96 | 96 |

## Actual five-scenario AC results (Day 33)
All five cases retain the same native load (483.18646 kWh) and PV (255.31425 kWh).

| Metric | Native | Uncontrolled | Independent | Joint | Network-aware |
|---|---:|---:|---:|---:|---:|
| Peak import (kW) | 40.22192 | 66.92121 | 46.23261 | 41.43493 | 41.43493 |
| Peak export (kW) | 28.57022 | 24.65119 | 17.55470 | 11.28756 | 11.28756 |
| Import (kWh) | 342.73814 | 524.08563 | 474.11504 | 461.89438 | 461.89438 |
| Export (kWh) | 101.71377 | 65.35294 | 14.21415 | 7.23958 | 7.23958 |
| Network loss (kWh) | 13.15216 | 13.89515 | 13.50115 | 13.38892 | 13.38892 |
| EV battery gain (kWh) | 0 | 72 | 72 | 72 | 72 |
| HP electricity (kWh) | 0 | 141.17585 | 138.35055 | 133.21670 | 133.21670 |
| Battery charge (kWh) | 0 | 0 | 45 | 45 | 45 |
| Battery discharge (kWh) | 0 | 0 | 40.6125 | 40.6125 | 40.6125 |
| Battery loss (kWh) | 0 | 0 | 4.3875 | 4.3875 | 4.3875 |
| Minimum voltage (pu) | 1.01456 | 1.01208 | 1.01401 | 1.01445 | 1.01445 |
| Maximum voltage (pu) | 1.02568 | 1.02529 | 1.02500 | 1.02500 | 1.02500 |
| Max line loading (%) | 13.51979 | 13.84933 | 10.92429 | 11.03943 | 11.03943 |
| Max transformer loading (%) | 25.69628 | 41.59382 | 29.23347 | 26.40706 | 26.40706 |
| Violating quarters | 0 | 0 | 0 | 0 | 0 |

Both joint methods returned the same reported iteration objectives: 590.197313, 589.721305 and 590.739764. All iterations had zero sampled violation quarters and zero LP slack. Iteration 2 had the lowest actual AC-evaluated objective; the final summary corresponds to that best candidate. Iteration 3 was worse, so the algorithm is not monotonically improving.

## Validation and interpretation
The successful run produced 480 final AC records (96 per scenario), in addition to intermediate solves. Device checks in the script enforce EV availability and departure energy, battery bounds and cyclic SOC, heat pump limits, cyclic temperature and exact RC thermal balance. The summary values imply 75.789474 kWh EV AC consumption for each added-device case. For the coordinated case the charge/discharge totals imply 4.3875 kWh battery losses and zero net battery energy change. The rounded daily summary gives a whole-system energy residual of about -0.000004 kWh for the coordinated case; the rounded data for all cases balance within 0.00001 kWh. The terminal summary rounds P/Q residuals to five decimal places; the subsequent read-only CSV audit confirms the actual residuals and device extrema below.

Against uncontrolled devices, network-aware scheduling reduces peak import by 38.08%, import energy by 11.87%, export energy by 88.92% and maximum transformer loading by 36.51%. Against independent flexibility, the corresponding reductions in peak import, import energy and export energy are 10.38%, 2.58% and 49.07%. Maximum line loading increases slightly versus independent flexibility. All scenarios remain within network limits. The joint unconstrained solution is also feasible and has identical reported metrics to the network-aware solution; **no incremental feasibility benefit from explicit network constraints is demonstrated on this day**. The native baseline has no incremental DER services and is contextual, not an equal-service comparator. The fixed-temperature and flexible heating cases follow different temperature trajectories. Export reduction is a feeder-level result, not a direct measurement of household PV self-consumption, nor a claim of monetary savings.

## Final device and numerical audit (local CSV outputs)

| Scenario | Minimum battery SOC (%) | Maximum battery SOC (%) | Terminal battery SOC (%) | Minimum indoor temperature (°C) | Maximum indoor temperature (°C) |
|---|---:|---:|---:|---:|---:|
| Uncontrolled | 20 | 20 | 20 | 21 | 21 |
| Independent | 20 | 77 | 20 | 20 | 22 |
| Joint without network limits | 20 | 77 | 20 | 20 | 22 |
| Network-aware | 20 | 77 | 20 | 20 | 22 |

All four added-device cases deliver 12 kWh of battery energy in each daytime and evening cohort at each of buses 7, 10 and 12 (72 kWh per scenario). The reported audit integrates one-hour charging setpoints and applies the 0.95 charger efficiency. The successful script execution additionally verifies the charging windows, power limits, cyclic thermal state and RC interval energy balance; the audit extrema alone do not independently prove those constraints. The battery cycles from 15 kWh to a maximum of 57.75 kWh and returns to 15 kWh in the three flexible cases. The uncontrolled battery remains idle at 15 kWh.

Across all 480 final records, the largest absolute active power residual is 4.1553305935027035e-10 kW and the largest absolute reactive power residual is 6.897930306375837e-10 kvar. Each of the five scenarios contains exactly 96 final records. All cases have zero reported violation intervals. This audit completes numerical validation of the selected benchmark operating cases; it is not validation against a field-monitored feeder.

## Limitations and next steps
This is a balanced, steady-state standard benchmark study, not a measured feeder validation. Device sizes, uptake and placement are pilot assumptions; outdoor temperatures are illustrative. Native PV and load data are benchmark profiles, not newly acquired empirical measurements. Hourly device scheduling and linearised network constraints are checked at 15-minute samples, not at every instant. The sample day is lightly loaded; all cases are feasible. There is no claim of violation elimination, global optimality, improved robustness or tariff savings. A future stress study should use a documented time-zone policy for seasonal profile selection and compare scenarios under predeclared higher load/PV penetration and uncertainty. Experiment 010 will test measurement-derived shapes separately, with explicit data provenance and historical reanalysis weather.
