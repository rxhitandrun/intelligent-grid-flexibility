# Experiment 003: PV Location and Output Sensitivity

**Date:** 11 December 2026

## Research question

How does the electrical location and instantaneous output of PV generation affect voltage, equipment loading, losses and operational feasibility in a radial residential distribution network?

## Methodology

The synthetic five-bus, 11 kV/400 V feeder from Experiment 002 was refactored into a reusable network construction function. Three 50 kW residential load groups operate at 0.95 lagging power factor. Total PV output was varied from 0 to 300 kW in 30 kW increments under four placement strategies: entirely at A, B or C, or equally distributed across all three residential buses. PV operates at unity power factor. All other network parameters remain constant.

Balanced AC Newton–Raphson power flow was performed in pandapower. Each case was checked for convergence, finite results, component counts, demand and PV consistency, PV allocation and active/reactive power balance. A separate regression test reproduced the published Experiment 002 operating point (30 kW PV at B and 30 kW at C). Operational feasibility was assessed separately using illustrative voltage limits of 0.95–1.05 p.u. and cable/transformer loading limits of 100%.

## Results

All 44 sweep cases passed the implemented numerical and model-consistency checks. Of these, 36 were operationally feasible, eight violated at least one modelled operating constraint, and 20 exhibited net grid export. The four zero-PV cases are repeated controls, giving 41 distinct sweep configurations. The reference regression test passed.

### Identical total PV output: 60 kW

| Placement | Grid import (kW) | Minimum voltage (p.u.) | Maximum cable loading (%) | Transformer loading (%) | Losses (kW) | Feasible |
|---|---:|---:|---:|---:|---:|---|
| A | 94.53779 | 0.95485 | 58.69798 | 27.16552 | 4.53779 | Yes |
| B | 93.29489 | 0.96335 | 56.53184 | 26.83325 | 3.29489 | Yes |
| C | 92.94039 | 0.97107 | 56.32892 | 26.73850 | 2.94039 | Yes |
| Distributed | 93.34970 | 0.96336 | 56.56322 | 26.84790 | 3.34970 | Yes |

PV at C reduced losses by 35.20% compared with PV at A for identical generation. The minimum voltage increased by 0.01622 p.u. (approximately 6.49 V on a 400 V base).

### Highest sampled feasible output

| Placement | Highest tested feasible output (kW) |
|---|---:|
| A | 300 |
| B | 270 |
| C | 240 |
| Distributed | 300 |

A and Distributed reached the upper sweep boundary. These values are sampled feasible outputs, not exact hosting capacities. The specific constraints responsible for each infeasible case should be identified from the voltage_ok, line_ok and trafo_ok columns of pv_sweep.csv.

### Numerical checks

Maximum absolute active power balance residual: 0.000001964 kW. Maximum absolute reactive power balance residual: 0.000000891 kvar. Both are below the implemented tolerance of 0.001 kW/kvar.

## Discussion

At 60 kW, the remote PV placement at C produces the lowest losses, highest minimum bus voltage and lowest maximum cable loading among the tested strategies. This is consistent with reduced upstream power transfers. However, placement C has the lowest highest sampled feasible output in the tested range. The results illustrate a location-dependent trade-off between performance at moderate generation and feasibility at high generation. The optimal placement cannot be established from a single operating point or objective.

## Limitations

The study uses synthetic, balanced, steady-state operating conditions with fixed residential demand and fixed unity-power-factor PV injection. It excludes time-varying irradiance, inverter apparent-power capability, phase imbalance, protection, uncertainty and detailed thermal behaviour. The 30 kW sampling interval and 300 kW sweep ceiling limit the resolution and scope of hosting-capacity conclusions. Numerical consistency and regression agreement do not constitute validation against measured network data.

## Reproduction

With the project's virtual environment activated, run:

```bash
python pv_location_study.py
```

Generated outputs:

- [Reference case](../results/experiment_003/reference_case.csv)
- [Full scenario results](../results/experiment_003/pv_sweep.csv)
- [Sensitivity figure](../results/experiment_003/pv_sweep.png)

## Next steps

Introduce 24-hour demand and PV profiles, evaluate the duration and severity of constraint violations, and develop flexible load and storage scheduling.
