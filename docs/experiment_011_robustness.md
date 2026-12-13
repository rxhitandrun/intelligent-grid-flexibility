# Experiment 011: Robustness, electrical stress and objective sensitivity

## Research questions and provenance

This simulation study extends Experiments 009–010 on SimBench `1-LV-rural1--0-sw`. The preceding repository checkpoint is `6451724`. Results below are derived from the locally executed terminal logs; detailed full-precision CSVs remain on the research computer. No field validation or global optimality is claimed.

## 011A: calendar-based multi-day comparison

2016 contains 35,136 quarter-hour observations and 366 calendar days. Calendar grouping retained 364 regular 96-quarter days; March 27 (92 records) and October 30 (100 records) were excluded as DST transition days. Seven dates were selected before optimisation: the reference, four seasonal median net-energy days, and the annual maximum import/export loss-free proxy days. Reference regression maximum absolute summary difference: 7.105427357601002e-15. Temperature and device assumptions are fixed across dates; each day resets initial and terminal states.

| Date | Uncontrolled peak kW | Independent peak kW | Coordinated peak kW | Reduction % |
|---|---:|---:|---:|---:|
| 2016-02-03 | 66.9212 | 46.2326 | 41.4349 | 38.0840 |
| 2016-01-29 | 57.6354 | 49.1936 | 39.5424 | 31.3922 |
| 2016-04-15 | 54.1999 | 50.6539 | 40.3948 | 25.4708 |
| 2016-06-15 | 53.6554 | 41.0585 | 35.9324 | 33.0312 |
| 2016-09-26 | 50.4750 | 41.4576 | 36.0788 | 28.5214 |
| 2016-01-01 | 79.6010 | 75.6032 | 75.6032 | 5.0223 |
| 2016-07-27 | 57.0665 | 43.8684 | 40.0165 | 29.8775 |

Mean reduction 27.3428%, median 29.8775%, sample standard deviation 10.5960 percentage points. All 35 scenario-days (3,360 final records) satisfy electrical limits and device/energy audits. Largest P/Q/energy residuals: 8.86026495228176e-10 kW, 2.121158500581477e-09 kvar, 5.3213664585882725e-09 kWh. On January 1 the optimised peak equals the native peak; battery throughput is zero. The exact timing mechanism requires inspection of schedules. July 27 joint peak export rises from 49.370327 to 58.947189 kW versus independent scheduling.

## 011B: electrical stress screen

Demand P/Q scaled together on January 1, installed PV capacity and production on July 27; original network ratings retained. All 1,920 attempted final records converged. The separate 384-record reference check reproduced 011A within 3.553e-15. Limits: 0.95–1.05 pu, 100% line/transformer loading. Violations are not nonconvergence.

| Multiplier | Demand uncontrolled transformer % | PV uncontrolled transformer % | Demand violations | PV violations |
|---:|---:|---:|---:|---:|
| 1 | 49.66286 | 40.13391 | 0 | 0 |
| 1.5 | 73.67673 | 65.28081 | 0 | 0 |
| 2 | 98.05457 | 90.61243 | 0 | 0 |
| 3 | 147.99584 | 140.81874 | 12 | 18 |
| 4 | 199.70200 | 190.41140 | 45 | 24 |

## Combined 011B–D methodology

Hourly EV, battery and heat-pump schedules; quarter-hour nonlinear AC sensitivities and final validation for joint and network-aware methods. Independent comparator retains hourly proxy and separate device categories. Three sequential LP iterations with trust regions; best AC candidate retained. Network-aware method first minimises maximum linearised constraint slack, with a 0.05 percentage-point safety margin, then minimises the weighted energy/peak objective. Final network candidate selection prioritises feasibility and maximum violation severity, not duration. The objective is import kWh + 0.25 export kWh + 3 peak import kW + lambda peak export kW + 0.02 battery throughput kWh (illustrative weights, not monetary tariffs). No PV curtailment. Original 009/010 results are preserved; new lambda=0 reference isolates the objective changes within the revised formulation. Improvement over the independent method combines coordination and finer network/peak resolution, so these effects are not separately identified.

### 011B: stressed optimisation

| Stress | Multiplier | Baseline transformer % | Uncontrolled transformer % | Joint transformer % | Network transformer % | Uncontrolled / joint / network violation quarters |
|---|---:|---:|---:|---:|---:|---|
| Demand | 2 | 95.60942 | 98.05457 | 95.60942 | 95.60942 | 0 / 0 / 0 |
| PV | 2 | 92.95061 | 90.61243 | 84.20715 | 84.20715 | 0 / 0 / 0 |
| Demand | 2.1 | 100.52552 | 102.97577 | 100.52552 | 100.52552 | 1 / 1 / 1 |
| PV | 2.1 | 97.99666 | 95.66125 | 88.93316 | 88.93316 | 0 / 0 / 0 |
| Demand | 2.2 | 105.45721 | 107.91263 | 105.45721 | 105.45721 | 1 / 1 / 1 |
| PV | 2.2 | 103.03649 | 100.70388 | 93.65372 | 93.65372 | 2 / 0 / 0 |
| Demand | 2.3 | 110.40468 | 112.86534 | 110.40468 | 110.40468 | 1 / 1 / 1 |
| PV | 2.3 | 108.07005 | 105.74026 | 98.36875 | 98.36875 | 7 / 0 / 0 |
| Demand | 3 | 145.49639 | 147.99584 | 145.49639 | 145.49639 | 12 / 10 / 10 |
| PV | 3 | 143.12881 | 140.81874 | 131.80794 | 122.34084 | 18 / 18 / 19 |

Demand feasibility boundary is bracketed by 2.0 and 2.1 for all tested methods. PV flexibility restores feasibility at 2.2 and 2.3 where baseline and uncontrolled operation violate limits, but all three flexible comparators achieve this. At 3x PV, network-aware scheduling decreases maximum transformer loading from 131.80794% to 122.34084% and peak export from 214.74163 to 199.34773 kW, while violation intervals rise from 18 to 19. This is severity mitigation, not feasibility restoration. Positive LP slack is conditional on the local linearisation and trust region, not proof of global infeasibility.

### 011C: aggregate device scaling

Scale identical parallel units at fixed locations and availability windows. Factors 1, 2, 4 correspond to 6, 12, 24 EVs (72, 144, 288 kWh), 15, 30, 60 kW battery power (75, 150, 300 kWh), and 9, 18, 36 kW aggregate heat-pump power. Both demand and flexible capacity grow.

| Operating day | Factor | Uncontrolled peak kW | Network peak kW | Reduction % | Network peak export kW | Network transformer % |
|---|---:|---:|---:|---:|---:|---:|
| 2016-02-03 | 1 | 66.92121 | 40.23836 | 39.87 | 10.97623 | 25.69628 |
| 2016-07-27 | 1 | 52.65905 | 32.15626 | 38.93 | 152.45136 | 93.65372 |
| 2016-02-03 | 2 | 93.77150 | 40.67105 | 56.63 | 0.00000 | 26.23946 |
| 2016-07-27 | 2 | 75.82512 | 37.64533 | 50.35 | 148.27660 | 91.10289 |
| 2016-02-03 | 4 | 147.93656 | 54.67845 | 63.04 | 0.00000 | 34.39131 |
| 2016-07-27 | 4 | 122.50085 | 49.20751 | 59.83 | 139.91644 | 85.99626 |

All coordinated cases are feasible. At higher penetration, relative peak reductions improve but absolute coordinated peak increases. Zero grid export at factors 2 and 4 on the reference day means zero observed reverse flow at sampled intervals, not zero losses or complete energy independence.

### 011D: peak export weight sensitivity

| Profile | Lambda | Network peak import kW | Network peak export kW | Transformer % |
|---|---:|---:|---:|---:|
| Native July | 0 | 34.33497 | 58.94719 | 36.71304 |
| RAPT | 0 | 39.16676 | 34.86848 | 25.38032 |
| Native July | 1 | 34.33175 | 40.90661 | 26.12191 |
| RAPT | 1 | 39.16373 | 24.77923 | 25.37861 |
| Native July | 3 | 34.33175 | 40.90661 | 26.12191 |
| RAPT | 3 | 39.16373 | 24.77923 | 25.37861 |
| Native July | 6 | 34.33175 | 40.90661 | 26.12191 |
| RAPT | 6 | 39.16373 | 24.77923 | 25.37861 |

At lambda=1, peak export decreases 30.60% for native July and 28.94% for RAPT relative to the new lambda=0 baseline, while peak import changes by less than 0.004 kW in both cases. Reported peaks plateau at lambda=3 and 6. This is an observed sensitivity plateau, not proof of identical schedules or a global Pareto frontier. Weighted scores at different lambda are not directly comparable as the objective changes. RAPT empirical date is 2017-02-03 transferred onto native reference 2016-02-03, with measured outdoor temperature. Baseline and uncontrolled regression checks passed; the combined log labels the empirical baseline 'Native baseline' although its shape is empirical.

## Completion and numerical validation

Combined study: 24 configurations, 120 scenario-days, 11,520 converged final AC records, 0 reported software/optimisation failures. 87 scenario-days feasible and 33 with limit violations; 19 of 24 network-aware scenario-days feasible. Counts include repeated reference configurations and are not independent observations. Total final records for 011A + full stress screen + combined = 16,800, or 17,184 including the separate stress reference screen. Full-precision residuals for the combined study should be independently checked from the saved CSVs using `experiment_011_final_audit.py` before committing.

## Limitations and interpretation

- Seven purposively chosen dates are not annual statistical inference; seasonal electrical profiles are not seasonal heating simulations.
- One feeder, idealised identical flexible devices, fixed locations, one empirical household shape and synthetic DER adoption. No field validation.
- Joint vs independent comparison confounds coordination with temporal resolution; joint vs network-aware uses the same temporal formulation.
- Local sequential LP and AC checks do not prove global feasibility or optimality. Network slack and overload count are distinct quantities; sustained thermal damage is not modelled.
- Demand/PV scaling is hypothetical, not a forecast; precise hosting capacity is not established by discrete tests. No economic or tariff claim.

## Reproduction

Use the recorded environment `requirements_empirical.txt`. Run from repository root, preserving existing results. Raw RAPT data are excluded from Git. `experiment_011_select_days.py`, `experiment_011_multiday.py --date 2016-02-03`, `experiment_011_multiday.py --all`, `experiment_011_stress_screen.py --reference-only`, `experiment_011_stress_screen.py`, `experiment_011_combined.py --all`, then `experiment_011_final_audit.py`. See saved provenance, schedules, iteration histories, summaries and quarter-hour results under `results/experiment_011/`.
