# Spatial compressed sensing at KW51

This benchmark reproduces Table 4 in Section 2.5.3. See the [formulation](KW51_CS_Formulation.pdf) and its [LaTeX source](KW51_CS_Formulation.tex) for the load, bearing and sparse modal terms.

## Run in MATLAB

Work in the parent folder containing `kw_run.m`. Use MATLAB R2023a or later with the standard JVM, Signal Processing Toolbox and Statistics and Machine Learning Toolbox. Install the [monitoring archives](../data/README.md) and [FE model and Stabil](../data/model/README.md) first. Run the following command to build the KW51 operators, develop both bearing models on D1–D16, predict E1–E4 and compute the table.

```matlab
report = run_KW51_benchmark;
```

If a completed KW51 core run is already in `results/`, reuse it with the following commands.

```matlab
report = kw_benchmark;
check_table4;
```

## What is compared

The CS fits estimate each bogie load within 120–440 kN. A sparse combination of 50 FE modes accounts for differences between the measured and predicted reference strains. The bearing variants use the same reference sampling interval and channel noise levels as their corresponding probabilistic models.

| Output label | Bearing contribution | Reference interval | Reference noise |
|---|---|---|---|
| CS0 | No fitted bearing movement | 0.02 s | 0.2 µε |
| CS2 and Proposed2 | Two bearings | 0.20 s | Estimated on D1–D16 |
| CS4 and Proposed4 | Four bearings | 0.20 s | Estimated on D1–D16 |

CS0 retains the two-bearing moving-load operator. The zero counts fitted bearing movements. All CS models infer loads from the reference strains independently of the proposed predictions. The workshop loads serve as a reference for the plots. No independent bogie weighing is available for the four evaluation trains.

## Outputs and checks

- `results/Table_04_CS_NRMSE_pct.csv` contains the five rows of Table 4.
- `results/CS/history_NRMSE_pct.csv` contains the errors at each target for E1–E4. Each error is the RMSE divided by the measured range and expressed as a percentage. Each reported median covers eight histories.
- `results/CS/bogie_loads_kN.csv` contains the 30 bogie estimates per method and the CS checks with a lower bound of 100 kN.
- `results/CS/` also contains the fits, numerical diagnostics, PDF plots and editable MATLAB figures.

The solver checks multiple starting points, synthetic load recovery and optimality. Scoring uses the same measurement times for all five fits. The separate `check_table4` function recomputes the medians from all 16 histories and checks rounding against the manuscript. No manuscript value enters the estimates.
