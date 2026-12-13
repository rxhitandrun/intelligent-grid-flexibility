# Experiment 010 — Measurement-derived electrical profiles and outdoor temperature

## Research question and design
Does coordinated flexibility retain its benefits when the SimBench residential demand and PV profiles are replaced by measured shapes, and what is the separate influence of measured outdoor temperature? Experiment 009 (commit `7763405`) is the reference. Case A changes electrical shapes while retaining its illustrative outdoor temperature; Case B changes only the outdoor temperature relative to A. Neither case reconstructs the actual measured household's network.

## Data acquisition and selection
- iHomeLab RAPT, Residential Power Traces for Five Houses, House E. Dataset: https://doi.org/10.5281/zenodo.3581895 ; paper: https://doi.org/10.3390/data5010017 (CC BY as recorded in the ingestion provenance). Archive `Data_vs01.7z`, MD5 `e8eac19943deda234be3d5a66d5e437a`. The initial transfer failed; resumption with IPv4 succeeded and matched the recorded checksum.
- Electrical file `data/raw/rapt/data/dfE_300s.hdf`, key `/data`, columns `E_total_cons_power`, `E_prod_power` (W). Weather file `dfE_3600s.hdf`, same key, column `E_weather_temperature_out` (degrees C). Both span 2016-12-01 00:00 to 2019-07-31 00:00 on regular naive timestamp grids. Electrical: 279,937 rows, 45 missing values per selected column. Weather: 23,329 rows, 492 missing outdoor-temperature values. No duplicate indices; no missing sampling timestamps. These are author-preprocessed measurements, not unprocessed sensor streams.
- Prior to optimisation, 888 full days with finite nonnegative electrical values, positive demand/PV energy and complete hourly weather were identified; 71 in February. Select the February date minimising hourly temperature RMSE against Experiment 009's illustrative profile, with date as tie-breaker. Selected 2017-02-03: load 18.071333 kWh, PV 7.021833 kWh, 5-minute peaks 6.421 and 1.965 kW. Temperature mean 6.375 C, range 3.9–10.5 C, RMSE 1.024695 C. The day is not typical of all eligible days (median demand 10.5889 kWh and PV 10.3719 kWh). Selection matches weather, not optimisation performance.
- Aggregate 288 five-minute interval-average power records to 96 quarter-hour means; convert W to kW; verify equal daily energy before and after. Hold each of 24 hourly temperatures constant over four quarters. No additional gap filling. Winter Swiss UTC+1 timestamp assumption: UTC start 2017-02-02T23:00:00Z, final sample 2017-02-03T22:45:00Z. Summer/DST conventions still need separate verification before forecasting.
- Processed CSV `data/processed/rapt_house_e_2017-02-03.csv` with SHA-256 `e4b5051ec6de79e93c2766ff3e611616e35832de816c1131484e7e3aa2476134`; companion JSON records source and output hashes, units, selection and assumptions.

## Electrical and DER model
Use the same `1-LV-rural1--0-sw` 15-bus SimBench network, native day index 33 (2016-02-03), and validated Experiment 009 solver: Newton–Raphson, DC initialisation, voltage angles enabled, maximum 30 iterations, connectivity checks, `numba=False`. Replace H0 load IDs 1, 3, 10 and PV IDs 0–3 with shared empirical shapes, preserving each replaced element's daily active-energy target and integrated native reactive load. Other profiles are unchanged. Reactive load is shaped by measured active load, not measured reactive power. Finite positive PV nameplate ratings, when available, are checked by the transfer function. Network-wide native demand 483.18646475 kWh and PV 255.31424978225175 kWh are preserved. Sharing a single shape introduces artificial synchronisation; it is not a diversity model.

For each replaced element, with measured quarter-hour power p(t) and native daily energy E, the transferred power is E*p(t)/(0.25*sum(p)). Units are consistent when p and E are expressed in kW and kWh. The existing device model is reused: six EVs (7 kW each, 95% efficiency, 12 kWh battery gain each); three equivalent heat groups (3 kW electrical heat pump each, conductance 0.375 kW/K, capacitance 3 kWh/K, illustrative temperature-dependent COP); 15 kW/75 kWh battery, charge/discharge efficiency 95% each, SOC 20–90%, initial/final 20%. Heating comfort 20–22 C, initial/final 21 C, uncontrolled comparator fixed at 21 C. Battery charging permitted 11:00–14:00, discharging 18:00–21:00; EV cohorts available 09:00–16:00 and 17:00–24:00. DER buses ordered [7,10,12], battery at bus 12. Added demand is hypothetical incremental electrification, not measured device adoption. Device power factor assumption is unity.

Five scenarios: no-added-device empirical baseline, uncontrolled devices, independently optimised device classes, joint without explicit network limits, and network-aware joint. Reuse hourly mean AC sensitivities and three sequential LP iterations with trust regions; retain selected candidates based on quarter-hour nonlinear AC evaluation. Objective combines imported energy, 0.25 times exported energy, 3 times peak import, 0.02 times battery charge/discharge throughput (illustrative weights, not tariffs); network-aware case prioritises constraint slack. Voltage limits 0.95–1.05 pu and line/transformer loading limits 100%. Peak export is not explicitly penalised. No claim of global optimum. See Experiment 009 methodology for equations.

## Actual local results
The following tables are transcribed from the successful local solver outputs, rounded. There are 96 final AC records per scenario, 480 per case, 960 total for A and B. Intermediate AC sensitivity and candidate solves are additional.

### Case A — measured electrical shapes, illustrative temperature

| Scenario | Peak import kW | Peak export kW | Import kWh | Export kWh | Network losses kWh | HP kWh | Battery charge/discharge kWh | Max transformer % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Baseline | 39.150306 | 49.173741 | 383.072573 | 141.562851 | 13.637507 | 0 | 0 / 0 | 30.867399 |
| Uncontrolled | 65.843780 | 45.269971 | 585.853741 | 126.423537 | 14.592661 | 141.175854 | 0 / 0 | 40.911940 |
| Independent | 49.395498 | 28.143256 | 522.306606 | 65.650773 | 13.818724 | 136.250420 | 30 / 27.075 | 31.064737 |
| Joint | 42.728156 | 44.319292 | 519.539827 | 63.018854 | 13.818047 | 134.653737 | 45 / 40.6125 | 27.956135 |
| Network-aware | 42.728156 | 44.319292 | 519.539827 | 63.018854 | 13.818047 | 134.653737 | 45 / 40.6125 | 27.956135 |

### Case B — measured electrical shapes and outdoor temperature

| Scenario | Peak import kW | Peak export kW | Import kWh | Export kWh | Network losses kWh | HP kWh | Battery charge/discharge kWh | Max transformer % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Baseline | 39.150306 | 49.173741 | 383.072573 | 141.562851 | 13.637507 | 0 | 0 / 0 | 30.867399 |
| Uncontrolled | 65.953309 | 45.494372 | 584.474926 | 126.287728 | 14.576505 | 139.949005 | 0 / 0 | 40.977863 |
| Independent | 48.548729 | 28.372931 | 520.741167 | 65.226035 | 13.791479 | 135.136964 | 30 / 27.075 | 30.561589 |
| Joint | 41.984656 | 44.352713 | 518.093853 | 62.968648 | 13.805493 | 133.270524 | 45 / 40.6125 | 27.976137 |
| Network-aware | 41.984656 | 44.352713 | 518.093853 | 62.968648 | 13.805493 | 133.270524 | 45 / 40.6125 | 27.976137 |

### Voltage and line loading (all cases: zero violating quarters/hours)

| Scenario | A min/max pu | A max line % | B min/max pu | B max line % |
|---|---|---:|---|---:|
| Baseline | 1.014724 / 1.028209 | 18.283732 | 1.014724 / 1.028209 | 18.283732 |
| Uncontrolled | 1.012245 / 1.027737 | 16.926140 | 1.012235 / 1.027764 | 16.713661 |
| Independent | 1.013778 / 1.026026 | 16.253669 | 1.013856 / 1.025992 | 15.951091 |
| Joint/network-aware | 1.014394 / 1.027621 | 17.071325 | 1.014463 / 1.027625 | 16.862827 |

Both joint methods selected iteration 3. AC-evaluated scores A: 665.917810, 665.477742, 665.191258; B: 662.230201, 661.786564, 661.502235. All LP slacks and AC violation counts zero. A's final joint/network-aware scores differ only by about 2.7e-11; reported metrics agree to shown precision. No incremental feasibility benefit from explicit network constraints is established.

## Numerical and service validation
Both runs report ENERGY AND DEVICE AUDIT PASSED. The baseline is identical in A and B, as expected without temperature-dependent added devices. All four added-device scenarios deliver 72 kWh battery energy to EVs; maximum individual EV energy error rounds to zero. Flexible schedules maintain 20–22 C and return to 21 C (terminal error rounds to zero); uncontrolled holds 21 C. Battery SOC 20–58% for independent, 20–77% for both joint cases, 20% throughout uncontrolled; all finish at 20%. Charge/discharge energy losses are 2.925 kWh (independent) and 4.3875 kWh (joint); EV conversion losses are 72/0.95 - 72 = 3.789474 kWh. Whole-system balance checks enforce absolute residual <1e-5 kWh, active/reactive power residual <0.01 kW/kvar. Exact maxima across all final records require reading saved CSVs; terminal values were rounded to six decimal places. Independently reconstructing Case B's coordinated energy balance from printed values yields approximately -6.84e-7 kWh (rounding-level residual): supply 518.093853+255.314250 kWh; demand, EV AC energy, HP, battery/network losses and export sum to the same within rounding.

## Interpretation
Relative to uncontrolled, coordinated peak import falls 38.08% in Experiment 009, 35.11% in A and 36.34% in B. In B, grid import and export energy fall 11.36% and 50.14%. Compared with independent, coordinated B reduces peak import 13.52%, import energy 0.51% and export energy 3.46%, but increases peak export 56.32% (28.373 to 44.353 kW) and battery charge throughput 50%. A shows a similar trade-off. Objective design matters; peak export is not directly penalised. Case B versus A reduces coordinated peak import 1.74%, HP energy 1.03% and import energy 0.28%. Native baseline export 101.714 kWh becomes 141.563 kWh with empirical shape transfer, despite equal daily energy. Joint export is much larger in A/B than the 7.240 kWh native case. Temporal overlap, shared shape and restricted flexibility windows may contribute; inspect actual profiles to establish mechanisms. The measured-temperature match was deliberately close, so modest differences cannot be generalised to extreme weather. These are controlled measurement-informed simulations, not field validation, and one chosen day does not demonstrate seasonal robustness. Explicit constraints do not improve already-feasible cases. Experiment 011 should test stressed conditions, multiple days and objective sensitivity without rewriting these results.

## Reproduction and artefacts
Use Python 3.14.7, numpy 2.4.6, pandas 2.3.3, scipy 1.18.1, pandapower 3.5.6, simbench 1.6.3, tables 3.11.1 (full dependency freeze separately). Obtain and verify original archive, extract as above; raw files stay excluded by `/data/raw/` in `.gitignore`. Preserve Experiment 009 and its output provenance. From repository root:

```bash
python experiment_010_study.py --prepare
python experiment_010_study.py --case A
python experiment_010_study.py --case B
```

The driver imports `benchmark_native_study.py` and `empirical_profile_ingest.py`; no weather API is called in these cases. Do not rerun cases into existing output directories; preserve or move existing outputs first. Results: `results/experiment_010/day_033/2017-02-03/case_a/` and `case_b/`. Each includes daily summary, quarter-hour records, violations, iteration history, device schedule/audit, native inventories, provenance and optional grid/voltage figures. Processed measurement CSV and JSON require attribution if redistributed; original archive is not committed. The old `benchmark_empirical_study.py` is an unvalidated alternative and is not part of this study. Study-day selection diagnostic was executed interactively; record its selection rule and actual outputs above; a reusable selection script can be added later for wider testing.

## Final full-precision numerical audit

Both Case A and Case B passed the final audit.

| Metric | Case A | Case B |
|---|---:|---:|
| Final AC records | 480 | 480 |
| Maximum P residual (kW) | 6.101417114601214e-10 | 6.101417114601214e-10 |
| Maximum Q residual (kvar) | 1.332185338605296e-09 | 1.332185338605296e-09 |
| Maximum energy balance residual (kWh) | 3.051864538861082e-09 | 3.051864538861082e-09 |
| Network violation quarters | 0 | 0 |

Both cases generated grid_kw.png and min_vm_pu.png.

Total final AC records across both cases: 960.
Energy and device audits passed.
Explicit network constraints demonstrated no additional
feasibility benefit under the tested conditions.
