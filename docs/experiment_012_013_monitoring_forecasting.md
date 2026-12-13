# Experiments 012 and 013: AC state estimation and historical forecasting for flexibility scheduling

## Status and reproduction

Actual local execution completed with both self-tests passing, 305 state-estimation records, 938 eligible forecasting dates and 12 completed realised AC comparisons with no reported failures. This note is based on the supplied terminal transcript, not independent inspection of the local CSV files. Run `python experiment_012_013_final_audit.py` to verify the saved outputs before committing. Previous experiment baseline: commit `59e9051`; retain all earlier results.

```sh
python experiment_012_state_estimation.py --self-test
python experiment_013_forecasting.py --self-test
python experiment_012_state_estimation.py --all
python experiment_013_forecasting.py --forecast
python experiment_013_forecasting.py --ac
python experiment_012_013_final_audit.py
```

The main drivers refuse to overwrite existing result directories. The final audit is read-only. The existing benchmark/empirical requirements are sufficient. No new package installation was needed in the reported execution. Source RAPT data (House E, author-preprocessed): [Zenodo DOI](https://doi.org/10.5281/zenodo.3581895); [data descriptor](https://doi.org/10.3390/data5010017). Raw data remain excluded from Git. Full household history in samples and predictions should remain local until redistribution terms and intended publication scope have been checked; metrics, source checksums, methods and reproduction instructions can be published without those full time series.

## 012: Balanced AC weighted least squares

The state comprises n voltage magnitudes and n-1 non-reference angles. With a known reference angle, construct complex voltage v and measurements h(x) = [abs(v), real(v conj(Ybus v)), imag(v conj(Ybus v)), abs(Yf v), abs(Yt v)]. The estimator minimises the squared whitened residuals (h(x)-z)/sigma using bounded nonlinear least squares. Central finite differences approximate the Jacobian. A numerical rank tolerance of 1e-7 is applied to the whitened Jacobian at the no-load initialisation and final state. Initial rank deficiency is flagged rather than reported as successful state recovery; this is a local numerical criterion, not a global observability proof. The solved pandapower internal PPC admittance matrices and bus mapping are checked. Branch currents are per-unit, identified by internal branch rows.

The synthetic feeder has three buses; the SimBench rural LV network uses four snapshots (slots 0, 48, 76 and 92) from the reference native day. Each snapshot has one noiseless recovery test and ten replications of six measurement cases (305 rows in total, not 305 independent random draws). Random errors are independent Gaussian within a measurement vector, with voltage sigma 0.003 pu and other sigma max(0.0001 pu, 0.02 abs(clean measurement)). This uses known simulated truth to specify noise variance, not uncertainty estimates calibrated from real devices. Missing measurements are removed independently with probability 0.35. One randomly selected voltage measurement is corrupted by +8 sigma. Screening removes at most one measurement whose largest normalised residual exceeds 3, subject to successful re-estimation. Critical measurements are excluded from residual diagnosis when leverage approaches one. Comparisons share noise draws within each trial; seed reuse at slot 0 across networks also limits independence. There is no real sensor deployment or false-positive screening experiment.

### Actual trial summary (terminal precision)

| Network | Case | Estimated / attempts | Mean V MAE pu | Mean V RMSE pu | Mean angle RMSE deg |
|---|---|---:|---:|---:|---:|
| Synthetic | Full | 10/10 | .001128 | .001129 | .001309 |
| Synthetic | No current | 10/10 | .001295 | .001297 | .001586 |
| Synthetic | Random missing | 9/10 | .003837 | .003839 | .008799 |
| Synthetic | Voltage only | 0/10 | NA | NA | NA |
| Synthetic | Bad data raw | 10/10 | .007888 | .007888 | .001920 |
| Synthetic | Bad data screened | 10/10 | .001394 | .001395 | .001410 |
| SimBench | Full | 40/40 | .000604 | .000605 | .002140 |
| SimBench | No current | 40/40 | .000604 | .000605 | .002554 |
| SimBench | Random missing | 8/40 | .000736 | .000798 | .129299 |
| SimBench | Voltage only | 0/40 | NA | NA | NA |
| SimBench | Bad data raw | 40/40 | .001690 | .001690 | .002188 |
| SimBench | Bad data screened | 40/40 | .000615 | .000615 | .002142 |

Five noiseless recovery checks passed the driver thresholds (voltage RMSE <1e-7 pu; angle RMSE <1e-5 deg). The reported mean error metrics for noisy cases are conditional on successful estimation, particularly important for the 35% missing case. Removing current sensors retains success in this highly instrumented setup; it does not imply that current sensors are generally unnecessary. Voltage-only observations cannot recover full AC state in this formulation. Single bad sensor identification succeeded 10/10 on the synthetic network and 40/40 on SimBench; screened mean voltage RMSE fell 82.31% and 63.61%, respectively (rounded source values). These are controlled simulated tests and do not estimate real-world detection reliability or specificity.

## 013: Day-ahead forecasting

Five-minute RAPT power in W is aggregated to mean hourly and quarter-hour power in kW, preserving integrated energy. Only complete nonnegative days with complete previous-day and previous-week lags are used; Swiss calendar DST transition dates are excluded, without asserting a summer timestamp timezone. No target-day power or weather observations are forecasting features. Inputs are previous-day and previous-week same-hour load/PV, previous-day means and sinusoidal calendar features. Training-only standardisation is used for linear least squares. Boosting fits 80 depth-one regression trees to residuals, using training quantile split candidates and learning rate 0.1. Predictions are clipped to nonnegative values. Persistence uses the previous day's corresponding hour.

| Split | First eligible date | Last eligible date | Days | Hourly rows |
|---|---|---|---:|---:|
| Train | 2016-12-08 | 2018-07-13 | 562 | 13488 |
| Validation | 2018-07-14 | 2019-01-20 | 188 | 4512 |
| Test | 2019-01-21 | 2019-07-30 | 188 | 4512 |
| Total | | | 938 | 22512 |

Models are fitted on training rows and independently selected for each target by validation MAE. Models are frozen during test; historical observations through the previous day are available at each forecast origin. Test metrics do not change model selection.

### Actual validation and test metrics

Errors are predicted minus observed. Energy bias is the signed sum over hourly errors (kWh). Values below are the reported terminal precision.

| Target | Split | Model | MAE kW | RMSE kW | Bias kW | Energy bias kWh |
|---|---|---|---:|---:|---:|---:|
| Load | Validation | Persistence | .301725 | .509807 | .001150 | 5.190000 |
| Load | Validation | Linear | .255313 | .370632 | .011611 | 52.388525 |
| Load | Validation | Boosted stumps | .258406 | .368743 | .025742 | 116.148141 |
| Load | Test | Persistence | .247847 | .426662 | .002006 | 9.053167 |
| Load | Test | Linear | .229417 | .321765 | .044190 | 199.383438 |
| Load | Test | Boosted stumps | .225942 | .314945 | .045229 | 204.072652 |
| PV | Validation | Persistence | .146537 | .366436 | .003614 | 16.304167 |
| PV | Validation | Linear | .154301 | .306580 | .016210 | 73.140934 |
| PV | Validation | Boosted stumps | .155143 | .312351 | .022858 | 103.135874 |
| PV | Test | Persistence | .215531 | .477866 | -.003405 | -15.361250 |
| PV | Test | Linear | .234675 | .412618 | .011998 | 54.135429 |
| PV | Test | Boosted stumps | .233083 | .409139 | -.001193 | -5.382082 |

Validation selects linear for demand and persistence for PV. Linear test demand MAE and RMSE improve 7.44% and 24.59% over persistence, but cumulative positive energy bias increases. Boosted stumps perform slightly better for test demand, but choosing them retroactively would compromise the test. PV persistence has the best test MAE, not the best RMSE. No weather forecast was available.

## Forecast-driven flexibility: realised nonlinear AC comparison

Three test dates were fixed by chronological positions (first, middle, last), not by forecast performance. Household demand/PV is transferred using fixed native reference element energies divided by training-period average daily household energy. No target-day actual energy normalisation is used. H0 P/Q shapes and PV are transferred, other native profiles remain fixed, PV is clipped to the fixed rating (or reference peak proxy), and outdoor temperature and hypothetical device configuration are kept fixed. This is a simulated transfer, not site validation. Both planning and realised evaluations use 96 AC slots with hourly device decisions, and the optimiser applies the Experiment 011 quarter-hour sensitivity formulation with export penalty 1. The same frozen schedule is evaluated on the realised quarter-hour profiles. Perfect hourly and perfect quarter-hour methods use hindsight and are comparators, not globally optimal bounds. State estimation results are not fed into scheduling in this implementation.

| Date | Method | Realised peak import kW | Realised peak export kW | Realised objective |
|---|---|---:|---:|---:|
| 2019-01-21 | Perfect quarter-hour | 39.265992 | 0 | 737.631006 |
| 2019-01-21 | Perfect hourly | 39.616600 | 0 | 738.830565 |
| 2019-01-21 | Persistence | 39.907391 | 0 | 739.790696 |
| 2019-01-21 | Validation selected | 40.537124 | 0 | 740.789997 |
| 2019-04-28 | Perfect quarter-hour | 39.226019 | 8.156856 | 598.394574 |
| 2019-04-28 | Perfect hourly | 40.088892 | 23.797092 | 629.703268 |
| 2019-04-28 | Persistence | 48.473810 | 23.941264 | 650.751089 |
| 2019-04-28 | Validation selected | 48.548287 | 23.941264 | 649.638356 |
| 2019-07-30 | Perfect quarter-hour | 32.552142 | 27.844872 | 505.828326 |
| 2019-07-30 | Perfect hourly | 47.347598 | 31.537317 | 551.112844 |
| 2019-07-30 | Persistence | 35.834825 | 37.685774 | 528.734035 |
| 2019-07-30 | Validation selected | 35.385240 | 38.600491 | 528.326527 |

All 12 realised comparisons reported AC_FEASIBLE with zero violation quarters; no software failures were reported. The expected 1152 planning and 1152 realised final AC records must be confirmed by saved-file audit. Maximum residuals are not in the terminal transcript and must be obtained from that audit. No uncontrolled comparator was included in 013, so report comparative schedule performance rather than claiming an absolute peak reduction from unmanaged load.

Mean realised objective over the three selected dates: quarter-hour hindsight 613.951302; hourly hindsight 639.882226; persistence 639.758607; validation selected 639.584960. The validation-selected strategy improves the three-day mean by only 0.0271% versus persistence, with one worse and two better outcomes. This small difference is descriptive, not statistically significant evidence of superiority. On July 30, forecast-driven schedules outperform hourly hindsight in realised score. Hourly aggregation and local optimisation mean hourly hindsight is not a guaranteed lower bound; negative differences are valid and must not be labelled negative regret against a global optimum. Relative to quarter-hour hindsight, selected-strategy realised scores are higher by 0.43%, 8.56%, and 4.45% on the three dates. All scores share the same illustrative objective, not an electricity tariff.

## Conclusions and limits

State estimation demonstrates the value of redundant measurements and simulated bad-data screening. Forecasting demonstrates modest demand accuracy gains, but better point forecasts do not guarantee better operational objectives. Three selected days on one benchmark and one transferred household history do not establish general deployment performance, robustness to forecast uncertainty, or field effectiveness. The work is a sequence of complementary methods, not yet a closed-loop state-estimation/forecast/control pipeline. Rolling-horizon MPC (014) is optional and should not delay the application or consolidated report. No novelty or literature-gap claim is established by these simulations alone.

## Final saved-file numerical audit

Experiments 012 and 013 passed the final audit.

Experiment 012:
- 305 trial records, 222 successful estimates.
- Five successful noiseless recoveries.
- Maximum noiseless voltage RMSE: 6.500764268666976e-15 pu.
- Maximum noiseless angle RMSE: 2.1847125407397578e-13 degrees.
- SimBench missing-data trials: 8 estimated,
  31 estimation failures, 1 initially rank deficient.
- Synthetic missing-data trials: 9 estimated,
  1 initially rank deficient.

Experiment 013:
- 938 eligible historical days.
- 22512 hourly samples.
- 54144 prediction records.
- 12 validated forecast metric combinations.
- 1152 planning and 1152 realised AC records.
- Zero planning or realised network violations.

Maximum planning residuals:
- P: 3.78309796683629e-10 kW.
- Q: 7.402703124971544e-10 kvar.
- Energy: 3.0302960141170843e-09 kWh.

Maximum realised residuals:
- P: 4.826070099106515e-10 kW.
- Q: 1.0392970663762602e-09 kvar.
- Energy: 3.2869227339915597e-09 kWh.

Mean realised objective:
- Quarter-hour hindsight: 613.9513019475993.
- Hourly hindsight: 639.8822257701495.
- Persistence: 639.7586066793818.
- Validation selected: 639.5849600061491.

Detailed historical household samples, predictions
and transferred time-series results are retained locally.
They can be regenerated using the original dataset
and the published scripts.

EXPERIMENTS 012 AND 013 FINAL AUDIT PASSED
