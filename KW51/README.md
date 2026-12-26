# KW51 | Virtual strain and bearing displacement

This case reproduces the KW51 analyses in Section 2. It starts with the monitoring records and bridge model. The program builds the finite element (FE) operators, screens passages, learns the bearing priors, predicts the withheld responses and plots the results. It does not read a previous experiment or the Garather Bach case.

## Run the case

1. Use 64-bit MATLAB R2023a or later with the JVM enabled, Signal Processing Toolbox and Statistics and Machine Learning Toolbox. Work in a writable folder with room for the uncompressed December and January recordings in the system temporary directory and for the generated MAT files in this case.
2. Follow [data/README.md](data/README.md) to add the December and January train archives and one set of measured modal records. Install the FE source and Stabil under [data/model](data/model/README.md). No code or search path changes are required.
3. Set the MATLAB current folder to the directory containing this README. Run the following commands, or open `main_KW51.m` and click **Run** for the full analysis.

```matlab
kw_run('check')   % Check the inputs and the Newmark integration kernel
main_KW51         % Run the complete case and draw the figures
```

The check reads the modal data and tests the installation. It leaves the train archives compressed. A full run also checks ZIP members, the selected trains and the numerical estimates. A failed check stops the affected step. The posterior simulations and sensitivity studies can take substantially longer than the initial FE assembly.

| Command | Scope |
|---|---|
| `kw_run('core')` | Rebuild through the E1–E4 predictions and Tables 2 and 3. |
| `run_KW51_benchmark` | Rebuild the core, compute the five Table 4 rows and check their reported precision. |
| `kw_benchmark` | Repeat the Table 4 comparison after a completed core run. |
| `kw_run('extras')` | Run the additional studies and figures after a completed core run. |
| `kw_run('plot')` | Redraw the figures from a completed full run. Keep the case inputs in place. |
| `kw_run('all')` | Same as `main_KW51`. |

A fresh core or full run preserves a nonempty `results/` directory as `results_previous_<timestamp>/`. The additional studies and plot replay write into the current results. Always start a fresh run after changing inputs or settings. The runner restores the original working directory, MATLAB path and random number state on exit. Files under `data/` are read only.

## Which records are used?

The selection uses the rail and reference signals before fitting either bearing model. The screening code reports **86 recorded passages, 56 passing the initial checks and 20 complete Desiro matches**. Use the generated `selection_audit.csv` and `geometry_audit.csv` to check the individual decisions. The 20 matches comprise 18 single units and two coupled units.

The 16 matches outside the evaluation set form D1–D16, ordered by time. Only D1–D5 preceded E1, so a separate four-bearing fit uses those five alone for E1. All 16 preceded E2–E4.

| Evaluation | Record after `traindata_` | Track | Axles |
|---|---|---|---:|
| E1 | `20191224_170117` | B | 24 |
| E2 | `20200111_171313` | A | 12 |
| E3 | `20200112_081124` | A | 12 |
| E4 | `20200112_171159` | A | 12 |

Three Girder A strain channels and the rail timing enter the predictions. Development displacement measurements establish the common translation for the four-bearing fit. The E1–E4 target amplitudes enter the scoring step after prediction. Target labels and sampling times are used to project predictions onto the measurement clocks.

## How to read the output

All outputs are under `results/`. The core writes the following files.

| Files | Contents |
|---|---|
| `selection_audit.csv`, `geometry_audit.csv`, `split.csv`, `matched.csv` | Passage selection, exclusion reasons, train geometry, tracks and D/E assignments. |
| `model_15.mat`, `blueprint_modal_bank.mat`, `operators.mat` | Rebuilt influence functions, FE modal projections and bearing operators. The bank includes 50 FE modes. The empirical correction uses the first six matched modes. |
| `development.csv`, `prepared.mat` | Learned strain scales, designs and bearing priors for the matched passages. |
| `*_Blueprint.mat`, `*_Two_predictions.mat`, `*_Four_predictions.mat`, `*_Early_predictions.mat` | Passage predictions. The blueprint estimates individual axle loads. The other models estimate bogie loads and bearing coefficients. `M916` includes the modal correction. `M0` re-estimates the coefficients without it. |
| `*_validation.mat`, `scores.csv`, `curves.csv`, `loads.csv` | Withheld measurements and masks, target errors and coverage, histories and inferred bogie loads. The load estimates are effective resultants. |
| `covariance.csv`, `covariance_by_model.csv` | Convergence of the discrepancy covariance and gain. The first file summarises the four-bearing fit. The second retains both fits by passage. |
| `correlations_by_passage.csv`, `Table_02_correlations.csv` | Per-passage and median posterior correlations and Pearson correlations for Leuven A, Leuven C and C minus A displacement. |
| `Table_03_median_NRMSE_pct.csv` | Median errors for two targets over four evaluation passages per response type. |

Units are seconds, microstrain, millimetres and kN. `scores.csv` reports NRMSE as a fraction of the measured range. Table 3 gives percentages. `curves.csv` stores the measured signal, load contribution, full prediction and pointwise 95% limits, and the refit where applicable. Empty numerical entries mark quantities that do not apply to a particular model.

The sensor placement study uses the eight MAT files in `extras/layout/` for repeatable pseudo-random draws and Sobol points. These contain no observations, selected layouts or fitted predictions. MATLAB reads these draws directly. The optional generator `extras/regenerate_draws.py` documents the original NumPy and SciPy seeds and versions. Its single output `extras/layout_draws.mat` takes precedence when present. Python is unnecessary for the MATLAB run.

### Figure 1 and coordinate checks

The full run redraws Figure 1 as `results/figures/Fig01_geometry.pdf` and stores its editable MATLAB version in `results/figures/editable/`. The upper view projects the beam elements from the assembled bridge mesh. The lower view shows both track centrelines and their rails in plan, with Brussels on the left and Leuven on the right. Track profiles use the three blueprint stations in the published `xrail_2_P` function.

The five gauge markers use the FE section faces whose strain maps match the official selection matrix. D1 and D2 on this figure mark the longitudinal displacement sensors at support nodes 3 and 4. In the passage tables, D1 and D2 identify development crossings. The generated `results/geometry_sensors.csv` lists each instrument's identifier and FE node coordinates in metres. These are FE section or support node locations. The strain calculation additionally accounts for the offset from the girder neutral axis. Plot replay reads `results/geometry.mat`.

## Layout study, dynamics and uncertainty

The 29 December recordings in `extras/december_ids.txt` define the separate track-amplitude check in Section 2.3. The code reopens those recordings, checks signal quality and compares strain RMS ratios over common sample times. The control applies one 100 kN axle travelling at 120 km/h on each track. This historical cohort and the 20 Desiro matches serve different purposes.

For the simulated layouts, the code rebuilds full-span influence maps and checks the five installed gauge rows against the official sensor definitions. It retains the original placement calibration from four development passages on 10, 14 and 15 December. The calibration for the main E1–E4 predictions uses all 16 development passages. The main layout run uses the installed and published section indices. It recalculates the train responses and errors, including the first held-out example from each plotted scenario. A separate [selection run](SEARCH.md) estimates the positions again using only the 600 training modal records.

| Folder under `results/` | Outputs |
|---|---|
| `placement/` | Track ratios, Table 1, 284 section-face errors per track and layout, and example histories for Figure 4. Eight scenarios each use 316 held-out modal records. |
| `sensitivity/axles/` | Single-axle shifts, whole-train shifts, insertions and omissions. The analysis repeats the fit with the affected bogie load preserved. |
| `sensitivity/blueprint/` | Joint load and modal-state inference with screening and convergence diagnostics for Figure 12. |
| `sensitivity/dynamic/` | Quasi-static control and dynamic predictions for 6, 12, 25, 50 and 100 modes. The root file `Table5_dynamic_NRMSE_pct.csv` contains all six rows. Zero denotes the quasi-static control with the six-mode correction. |
| `sensitivity/intervals/` | Load priors, reference noise, temporal correlation, sampling intervals, coverage and interval widths for Figures 12–13. |
| `CS/` | Table 4 errors by passage, individual bogie loads, numerical diagnostics and comparison figures. |

## Spatial compressed sensing

The complete run includes [the Table 4 benchmark](CS/README.md). For the comparison alone, run `run_KW51_benchmark`. It rebuilds the development and evaluation inputs, estimates the three CS models, then scores them alongside the proposed two- and four-bearing models. The five rows are written to `results/Table_04_CS_NRMSE_pct.csv`.

## Check the run against the manuscript

The core expects 52 scored histories. These cover four targets, four evaluation passages and three principal models, plus the four E1 histories based on D1–D5. Compare the medians in the generated Table 3 with these published values. They are checks only and do not enter the calculation.

| Response, NRMSE (%) | Blueprint | Two full | Two refit | Four full | Four refit |
|---|---:|---:|---:|---:|---:|
| Girder C strain | 17.44 | 13.59 | 13.60 | 5.21 | 5.19 |
| Leuven displacement | 50.42 | 31.81 | 31.82 | 25.35 | 25.55 |

The run uses the numerical settings and seed in `src/numeric_settings.json`. FE factorisation and posterior sampling may differ slightly across MATLAB releases and platforms. If the results disagree materially, check the selected events, modal record fingerprint and FE model release before interpreting any figures.

## Source guide

- `src/kw_preflight.m`, `src/kw_read_tracking.m` and `src/+kw51bearingio/` check and read the measured inputs.
- `src/g20_prepare.m` screens the data, builds the FE operators and estimates development parameters. The drawing-based and two-bearing models retain the longitudinal restraint at Brussels. The four-bearing variant releases it and removes common translation from the relative displacement basis.
- `src/g20_predict.m` and `src/g20_fit.m` estimate the withheld-passage loads and responses. `src/g20_score.m` and `src/kw_tables.m` evaluate the predictions.
- `kw_extras.m` coordinates the additional analyses and plotting routines under `extras/`.

Please cite the [KW51 monitoring data](https://doi.org/10.5281/zenodo.3745914), the [KW51 FE model](https://doi.org/10.5281/zenodo.17366772) and [Stabil](https://doi.org/10.1002/cae.22391) when reusing this analysis.
