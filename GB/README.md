# Garather Bach bridge

This folder reproduces the Garather Bach analysis in Section 3 of the paper. It builds a shell and beam model, updates mass and stiffness against shaker observations, develops two support models on the 2022 trains and evaluates both on the 2025 trains. The numerical inputs comprise campaign files supplied by the reader and two small tables of identified shaker measurements distributed here.

## Quick start

For a quick check before downloading the campaign data, run `gb_selftest` in MATLAB. It tests the mesh, shaker weighting, a crossing grid, Gibbs sampling and conditional moments with synthetic inputs. It does not evaluate the bridge predictions.

1. Use 64-bit MATLAB R2023a or later with the JVM enabled, Signal Processing Toolbox and Optimization Toolbox. Use a short writable path with room for extracted HDF5 recordings and model results.
2. Place the campaign files and the Stabil toolbox under [data](data/README.md). Keep the original file names. You can leave the recording archives zipped.
3. Set the MATLAB current folder to this folder, then run the checks and the main script.

```matlab
gb_run('check')
main_GB
```

You can also open `main_GB.m` and press **Run**. The check inventories recordings, metadata and toolboxes and builds the shaker ensemble. Channel values, time grids, fit convergence and laser eligibility are checked during the analysis. The main script restores the MATLAB search path and random state when finished. It writes under `results/` and reads the supplied data without modifying them.

The full computation is substantial. It fits 24 passages at six mode counts for each of two support models, with and without the modal term. It also recomputes 48 controls at 79 modes and the earlier two-bearing control at the 25 Hz cutoff. Each reported fit uses 16,000 retained posterior samples. Progress appears in the Command Window. Running the main script again recomputes the models and overwrites their outputs in this copy. ZIP members already extracted with matching size and source checksum metadata can be reused.

To regenerate PDFs after a complete run, use `gb_run('plot')`. Retain the complete `results/` tree and the supplied shaker observations for this step. After changing inputs or model settings, rerun `main_GB` first.

## What the scripts do

1. **Model update.** `src/fe/GB_MK_fit.m` assembles nominal matrices and solves for residual mass participation, mass redistribution, the steel stiffness multiplier and the upper-flange spring multiplier. Shaker frequencies and four-station shape agreement identify the bending and torsional modes. The mass-only and stiffness-only fits are calibration comparisons. All passage predictions use the joint update. Nominal geometry and model assumptions are recorded in `config/model.json`.
2. **Reference measurements.** `src/io/gb_references.m` uses upstream rail strains and campaign protocols to determine train speed and entry time. Only A031 and B053 enter the strain likelihood. The 12 development passages use 2022 static weighing. The exact train lists are in `config/event_sets.json`.
3. **Support models.** `src/solve/gb_develop.m` recalculates the modes, strain scale and bearing prior for each layout at 6, 12, 25, 50, 79 and 100 modes. BA is fixed longitudinally at 1.0 m. BB at 1.0 m slides only in the three-bearing model. Both models let BA and BB slide at 17.4 m. Two reference strains identify at most two independent directions of movement. The three-bearing model fixes the remaining direction to zero. Each retained direction uses five time coefficients.
4. **Prediction.** `src/solve/gtRun.m` jointly infers eight effective bogie loads and the bearing response. For each train and layout, `P{1}` includes modal variability and `P{2}` is a separate fit omitting it. Both retain uncertainty in load transfer, compliance and strain recovery. The 79-mode `noBearing` fit sets bearing movement to zero while retaining the modal correction. The per-passage files include means, pointwise intervals and convergence diagnostics.
5. **Validation.** `src/validation/gb_assess.m` reads the four withheld strain channels, 2025 weighing and laser observations after prediction. The 24 passages yield 96 strain histories. The laser quality checks yield 20 BA and 19 BB profiles. The timestamp shift for each test day is the median lag across the other days, estimated from laser and accelerometer measurements. The near-midspan peak profile and the synchronous history are separate comparisons. Paired bootstrap intervals use 10,000 resamples of whole passages.
6. **Figures.** `plots/gb_figures.m` rebuilds PDFs under `results/figures/`. Figure 15 is a workflow diagram typeset in the paper.

## Reading the results

| Files under `results/` | Contents |
| --- | --- |
| `StaticCheck.csv`, `Shaker.csv`, `Search.csv` | Nominal and updated spring-free static checks, model parameters and calibration trace |
| `ShakerStates.csv` | Frequencies, damping ratios, state weights and source runs |
| `GB23_Development2.csv`, `GB23_Development3.csv` | Training error, strain scale, highest frequency and modal matches |
| `Two/`, `Three/` | Models by mode count and individual files in `predictions/M*/` |
| `GB23_Modes.csv` | Figure 17 errors and paired intervals. Gain is error without modal correction minus error with it |
| `GB23_Records.csv`, `GB23_Loads.csv`, `GB23_Fits.csv` | Record scores, load comparisons and numerical convergence |
| `GB23_Controls.csv`, `GB23_BearingCoverage.csv`, `GB23_ResidualTransfer.csv` | 79-mode bearing and residual-transfer checks |
| `GB23_Movements.csv` | Far-end bearing peak ratios and the two-bearing equal-variance check at 0.86 s |
| `GB23_LaserClock.csv`, `GB23_Synchronous.csv` | Per-passage timing and synchronous deflection errors |
| `figures/GB_Fig*.pdf` | Figures 14 and 16–20, with separate BA and BB deflection plots |

Figure 16 is exported in two scales. `GB_Fig16_ShakerModes.pdf` uses one unit Euclidean norm per mode across the four shaker stations for both the FE and shaker vectors. `GB_Fig16_PeakScale.pdf` uses the earlier peak FE normalisation and fits the marker amplitudes by least squares. The shapes, frequencies and modal assurance criteria are unchanged. `GB_ModalComparison.csv` records the independent nine-station comparison.

The displacement coverage control compares zero movement with the inferred movement for the same restraint layout. The original zero-movement benchmark retained all modes up to 25 Hz. This gives 78 modes for two bearings and 79 for three. Use the `CoverageZero_pct` column for that comparison or `CoverageZero79_pct` to compare at exactly 79 modes in both layouts. The transfer control evaluates strains before and after conditioning on residuals at the reference gauges. The equal-variance control holds loads and modal discrepancy fixed. Seed settings are included in `config/prediction_config.json` and `src/validation/gtScore.m`. Eigenvalue and optimisation tolerances can lead to small differences across MATLAB releases and platforms.

For the separate calibration sensitivity study, see [UPDATING.md](UPDATING.md). It is optional and is excluded from the main run.

## Table 6 static check

Table 6 lists the nominal inputs in its upper part. Its lower part compares the **jointly updated FE model with the upper-flange springs removed** against the simply supported beam in [Brötzmann, 2025, Eq. (5.2)](https://doi.org/10.26083/tuprints-00031030). Use the `Combined` row marked `Table6_FE` in `StaticCheck.csv` for that comparison.

| Model | Midspan deflection (mm) | Equivalent EI (GN m²) |
| --- | ---: | ---: |
| Reference beam in Table 6 | 1.647 | 5.581 |
| Nominal FE without springs | 1.673 | 5.493 |
| Combined FE without springs | 1.601 | 5.739 |

The static check splits a 100 kN downward load equally between the two deck nodes at midspan and averages their deflections. It computes equivalent bending stiffness as `EI = P L³ / (48 δ)` for the 16.4 m span. The fitted structural stiffness multiplier of about 1.04478 explains the difference between the two FE rows. The code subtracts each model’s own upper-flange spring matrix for this comparison only. The train predictions retain the updated springs.

## Verification

Isolated MATLAB checks using the campaign archives covered the FE build, shaker parameter fit, all 39 laser records and both bearing layouts at 79 modes for 2025 runs 04, 12 and 22. The 84 shaker-state frequencies, damping ratios and weights agreed within 1e-14 of the study ensemble. Figures 18–20 were drawn from the three example runs. Figure 17 was checked separately using the original mode summary. A full run is still needed to verify all mode counts and aggregate scores. See the [verification notes](../VERIFICATION.md) for details.

## Inputs and attribution

- Campaign data follow M. M. Rupp et al., *Real-world dataset collection for drive-by and direct monitoring of railway bridges*, [version 1.1.0](https://doi.org/10.5281/zenodo.19046962). Use the Bridge West train and laser records and their metadata.
- See [the shaker input notes](shaker_informed/data/README.md) for the two included tables. The reproducible workflow starts from identified shaker observations. Raw shaker signal identification is outside this release.
- The model follows S. R. Lorenzen, [doctoral thesis, TU Darmstadt, 2023](https://doi.org/10.26083/tuprints-00026426), with the geometric assumptions listed in the configuration. The nine-station ambient and FE reference ordinates in Figure 16 were digitised and transformed from thesis Figure 7.14. These transformed ordinates and the adapted figure are attributed to S. R. Lorenzen and shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
- The FE element routines use [Stabil, François et al., 2021](https://doi.org/10.1002/cae.22391). Install a compatible copy separately under `data/Stabil/` and observe its licence.
