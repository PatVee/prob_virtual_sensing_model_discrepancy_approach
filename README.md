# Railway bridge virtual sensing in MATLAB

Reproduction code for the revised study of strain and displacement under uncertain moving loads at **KW51** and **Garather Bach**.

Vincent Ifeanyi Ike, André Jesus and Mohamed Shaheen

## Choose a calculation

Download the [complete repository](https://github.com/PatVee/prob_virtual_sensing_model_discrepancy_approach/archive/refs/heads/main.zip) for the full analysis, including the gauge layout and sensitivity studies. The following smaller packages can each be run independently after supplying the indicated inputs.

| Analysis | Download | Inputs | MATLAB command inside the extracted folder |
|---|---|---|---|
| KW51, Tables 2 and 3 | [KW51 core](https://github.com/PatVee/prob_virtual_sensing_model_discrepancy_approach/raw/main/packages/KW51_Core_MATLAB.zip) | [Train and modal data](KW51/data/README.md), [FE model and Stabil](KW51/data/model/README.md) | `kw_run('core')` |
| Spatial compressed sensing, Section 2.5.3 and Table 4 | [KW51 CS benchmark](https://github.com/PatVee/prob_virtual_sensing_model_discrepancy_approach/raw/main/packages/KW51_Spatial_Compressed_Sensing_Benchmark.zip) | Same KW51 inputs. Includes the core code. | `run_KW51_benchmark` |
| Garather Bach, Section 3 | [Garather Bach](https://github.com/PatVee/prob_virtual_sensing_model_discrepancy_approach/raw/main/packages/Garather_Bach_MATLAB.zip) | [Campaign measurements, metadata, weights and Stabil](GB/data/README.md) | `main_GB` |

Use MATLAB R2023a or later with the Java runtime and Signal Processing Toolbox. KW51 also requires Statistics and Machine Learning Toolbox. Garather Bach requires Optimization Toolbox. Use a short, writable directory and keep just one case on the MATLAB path at a time. The data providers distribute the original campaigns and external FE software separately.

## Run the full study

1. Extract the complete repository. From the root, run `verify_package` to check the revised files. This ignores local measurements and generated outputs.
2. Follow the [KW51](KW51/README.md) or [Garather Bach](GB/README.md) instructions to install the inputs under the corresponding `data/` folder.
3. For KW51, set the working folder to `KW51`, run `kw_run('check')` and then `main_KW51`. For Garather Bach, work in `GB`, run `gb_run('check')` and then `main_GB`. The optional `gb_selftest` runs without campaign data.
4. Inspect each case’s `results/` folder. The figures are under `results/figures/`. From the repository root, use `compare_manuscript('KW51')` or `compare_manuscript('GB')` after a full run. See [verification notes](VERIFICATION.md) for the checks performed and a rounding difference in Table 5.

The current analyses are in `KW51/` and `GB/`. The earlier `KW51_Probabilistic_Ensemble_MATLAB_BLUEPRINT_R2025a_FIX/`, `KW51_modal_only/` and `BridgeWest_Stabil_v3_2_JointPhysicalUpdate_v1/` directories remain available for the original study. Keep them off the MATLAB path when reproducing the revision.

## Reproduce Table 4

The [benchmark](KW51/CS/README.md) compares spatial compressed sensing with and without bearing variability against the proposed two- and four-bearing models. The fit uses D1–D16 for development and E1–E4 for evaluation. The [formulation](KW51/CS/KW51_CS_Formulation.pdf) describes the independent estimation of individual bogie loads.

Run `run_KW51_benchmark` to start from the measurement archives. To reuse an existing core run, use the following commands from the KW51 folder.

```matlab
report = kw_benchmark;
check_table4;
```

The check recomputes the ten medians from the individual target histories. It compares the results with Table 4 at the reported precision.

| Manuscript item | Output in the corresponding `results/` directory |
|---|---|
| KW51 layout study, Table 1 | `placement/Table1_layouts.csv` |
| KW51 correlations and prediction errors, Tables 2 and 3 | `Table_02_correlations.csv`, `Table_03_median_NRMSE_pct.csv` |
| KW51 benchmark, Table 4 | `Table_04_CS_NRMSE_pct.csv`, `CS/history_NRMSE_pct.csv`, `CS/bogie_loads_kN.csv` |
| KW51 moving-load comparison, Table 5 | `Table5_dynamic_NRMSE_pct.csv` |
| Garather Bach stiffness check, Table 6 | `StaticCheck.csv` |
| Garather Bach calibration and predictions | `Shaker.csv`, `GB23_Modes.csv`, `GB23_Controls.csv`, `GB23_Synchronous.csv` |

## Sources and reuse

Cite the associated paper and data providers when using the scripts. The [KW51 monitoring data](https://doi.org/10.5281/zenodo.3745914), [KW51 FE model](https://doi.org/10.5281/zenodo.17366772), [Garather Bach measurements](https://doi.org/10.5281/zenodo.19046962) and [Stabil](https://bwk.kuleuven.be/bwm/stabil) retain their providers’ terms. See the [shaker input notes](GB/shaker_informed/data/README.md) for the two supplied modal tables. The Garather Bach mode-shape comparison includes transformed ordinates from [Lorenzen (2023), Figure 7.14](https://doi.org/10.26083/tuprints-00026426), under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
