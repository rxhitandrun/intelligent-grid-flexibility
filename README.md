# Intelligent Grid Flexibility

**AC-validated coordination of distributed energy resources, from network modelling to forecast-driven scheduling.**

Independent computational research by Rohith Menon, undertaken as preparation for doctoral research in distribution network flexibility. This is a personal research project, not a university-affiliated project or a field deployment.

**Status:** Experiments 001–013 executed and numerically validated. Results checkpoint: [`5e6e6b0`](https://github.com/rxhitandrun/intelligent-grid-flexibility/commit/5e6e6b0). Reliability-aware market bidding remains proposed work.

## Research question

How can electric vehicles (EVs), battery energy storage and heat pumps be coordinated to reduce import/export peaks and respect distribution network limits while meeting consumer energy and comfort requirements? What limits their usefulness under stressed operating conditions, incomplete measurements and imperfect forecasts?

The next research question is how to translate feasible flexibility into a reliable, time-bound market commitment. This repository currently evaluates scheduling and sampled electrical feasibility, not contracted delivery probabilities or commercial bidding performance.

## Selected findings

| Study | Observed result | Interpretation |
| --- | --- | --- |
| 009: SimBench reference day | Peak import 66.92 → 41.43 kW; export energy 65.35 → 7.24 kWh | Coordinated versus uncontrolled devices; both joint methods feasible |
| 010: measured-shape transfer, case B | Peak import 65.95 → 41.98 kW | 36.34% reduction; coordinated peak export is higher than independent scheduling (44.35 vs 28.37 kW) |
| 011A: seven selected days | Mean peak import reduction 27.34%; range 5.02–38.08% | Descriptive, not an annual estimate |
| 011B: PV stress | At 2.3× PV, uncontrolled 105.74% transformer loading and 7 violating quarters; coordinated 98.37% and zero | Independent scheduling also restores feasibility; not an isolated network-constraint benefit |
| 011B: severe PV stress | At 3× PV, maximum transformer loading 131.81% → 122.34% with explicit network constraints | 9.47 percentage-point reduction versus joint unconstrained; violations increase 18 → 19 quarters |
| 011C: 4× DER scaling | Peak import 147.94 → 54.68 kW (63.04% reduction) | Reference day, relative to uncontrolled 4× devices; not a reduction versus lower penetration |
| 011D: peak-export penalty | Peak export falls 30.60% (native July) and 28.94% (RAPT-derived day) | Relative to revised zero-penalty joint reference; peak import nearly unchanged |
| 012: WLS state estimation | Mean voltage RMSE 0.000605 pu with full noisy benchmark measurements; 40/40 deliberately corrupted sensors identified | Simulated measurements, single-sensor corruption |
| 013: historical forecasting | Validation-selected linear demand forecast improves test RMSE 24.59% vs persistence | PV selects persistence; mean realised scheduling objective improves only 0.0271% on three dates |

All 12 forecast-driven/hindsight scheduling comparisons were feasible at the 96 realised quarter-hour samples. The results are simulations under stated assumptions, not a claim of guaranteed delivery or real-world savings.

## Experimental programme

| ID | Investigation |
| --- | --- |
| 001 | Basic nonlinear AC power flow with PV |
| 002 | Synthetic residential distribution feeder |
| 003 | PV placement and capacity sensitivity |
| 004 | Daily time-series AC analysis |
| 005 | Battery storage flexibility |
| 006 | EV charging flexibility |
| 007 | Heat-pump thermal flexibility |
| 008 | Joint DER scheduling and network constraints |
| 009 | Standard SimBench benchmark transfer |
| 010 | RAPT measured demand/PV shape transfer and temperature sensitivity |
| 011 | Selected-day robustness, electrical stress, device scaling and objective sensitivity |
| 012 | Nonlinear weighted least-squares state estimation |
| 013 | Historical day-ahead forecasting and realised AC scheduling |

## Methodology

- Balanced nonlinear AC power flow with pandapower; benchmark `1-LV-rural1--0-sw` (15 buses, 13 lines, one transformer, 13 native loads and four PV generators).
- Hourly DER decisions, with EV availability/departure energy, battery SOC/efficiencies/cyclic state, and RC building thermal dynamics/comfort limits.
- Sequential linear programming using local AC sensitivities; explicit network-aware scheduling prioritises constraint slack before an illustrative weighted import/export energy, peak and battery-throughput objective.
- From Experiment 011B–D, joint scheduling uses quarter-hour sensitivities; final nonlinear AC checks use 96 samples/day. The independent comparator retains hourly approximations, so its comparison with joint scheduling also includes a resolution difference.
- Research limits: 0.95–1.05 pu voltage and 100% equipment loading. Convergence and limit compliance are separate outcomes.
- Simulated noisy measurements and Jacobian-rank diagnostics for state estimation; chronological train/validation/test splits for forecasting. Forecast schedules are frozen and assessed against realised profiles; state estimates are not yet linked to control.

## Reproduce the experiments

Reported environment: Python 3.14.7, pandapower 3.5.6, SimBench 1.6.3, NumPy 2.4.6, pandas 2.3.3 and SciPy 1.18.1. The dependency freeze is in [`requirements_empirical.txt`](requirements_empirical.txt). Cross-platform reproduction has not been established.

```bash
git clone https://github.com/rxhitandrun/intelligent-grid-flexibility.git
cd intelligent-grid-flexibility
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements_empirical.txt
python -m pip check
python experiment_012_state_estimation.py --self-test
python experiment_013_forecasting.py --self-test
```

**Preserve the published outputs.** Several drivers intentionally refuse to overwrite existing output directories. Use a separate working copy, move the relevant existing results outside the expected output paths before regenerating them, and retain prerequisite results until their downstream stages have run. The following sequence is for regeneration, not a command to overwrite published CSVs.

### Benchmark and empirical studies

```bash
python benchmark_native_study.py --day-index 0
python benchmark_native_study.py --day-index 33
python benchmark_native_study.py --day-index 33 --der
```

For empirical studies, download the original [RAPT archive](https://doi.org/10.5281/zenodo.3581895) and extract House E's author-preprocessed HDF files into `data/raw/rapt/data/` (`dfE_300s.hdf`, `dfE_3600s.hdf`). Follow the provenance and archive verification instructions in the Experiment 010 documentation before running:

```bash
python experiment_010_study.py --prepare
python experiment_010_study.py --case A
python experiment_010_study.py --case B
python experiment_011_select_days.py
python experiment_011_multiday.py --date 2016-02-03
python experiment_011_multiday.py --all
python experiment_011_stress_screen.py --reference-only
python experiment_011_stress_screen.py
python experiment_011_combined.py --all
python experiment_011_final_audit.py
```

### Monitoring and forecasting

```bash
python experiment_012_state_estimation.py --all
python experiment_013_forecasting.py --forecast
python experiment_013_forecasting.py --ac
python experiment_012_013_final_audit.py
```

The final 012–013 audit requires locally regenerated historical samples, predictions and detailed AC schedules, which are not included in the published repository. The published aggregate metrics and provenance can be inspected without regenerating these data.

## Documentation and results

- [009 — SimBench benchmark](docs/experiment_009_benchmark.md)
- [010 — Empirical profile integration](docs/experiment_010_empirical.md)
- [011 — Robustness and stress studies](docs/experiment_011_robustness.md)
- [012–013 — Monitoring and forecasting](docs/experiment_012_013_monitoring_forecasting.md)
- [Consolidated research report (PDF)](docs/intelligent_grid_flexibility_report.pdf)
- [Results](results/): selected CSV summaries, schedules, audits and provenance as applicable.

Experiment 011 produced 17,184 converged final AC records including screening and reference checks; repeated cases are not independent observations. Experiments 012–013 passed final audits: 305 state-estimation trial records, 938 eligible historical days, 54,144 prediction rows, 1,152 planning and 1,152 realised AC records. Expected electrical violations and unsuccessful estimates are retained as outcomes, not silently removed.

## Data and attribution

- Meinecke et al., *SimBench—A Benchmark Dataset of Electric Power Systems to Compare Innovative Solutions Based on Power Flow Analysis*, Energies (2020). [DOI](https://doi.org/10.3390/en13123290). See [SimBench](https://simbench.de/) for dataset terms.
- Huber et al., *Residential Power Traces for Five Houses: The iHomeLab RAPT Dataset*, Data (2020). [Paper](https://doi.org/10.3390/data5010017); [dataset](https://doi.org/10.5281/zenodo.3581895); [processing code](https://github.com/ihomelab/RAPT-dataset). RAPT is author-preprocessed; the transfer is measurement-informed, not a real feeder measurement.
- Raw datasets, full household histories and detailed Experiment 013 outputs are not published here. Consult the original dataset terms before redistribution; source code permissions do not supersede data licences.

## Limitations and future research

The work uses one balanced LV benchmark, hypothetical DER placements and capacities, selected operating days and one household's transferred profiles. Local sequential optimisation is not a global AC optimality proof. Sampled limits do not prove continuous-time or transient stability; no unbalanced three-phase or field validation is claimed. Forecast-driven scheduling is open-loop, with three realised test dates; estimation and forecasting are complementary, not an integrated closed-loop controller.

A proposed extension is to define an explicit baseline and service duration, compute AC-feasible flexibility commitments with recovery constraints, quantify joint delivery probability under correlated uncertainty, and compare deterministic and reliability-constrained bids on held-out scenarios. Network-secure bidding is already established in the literature (e.g. [Iria et al., 2022](https://doi.org/10.1016/j.segan.2022.100666)); novelty would require a more precise literature-supported question. No market bidding, reliability calibration, settlement or MPC results are claimed here.
