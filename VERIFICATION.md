# Reproduction checks

The original package checks used isolated MATLAB R2023a workers and copies of the input files. The tests covered individual stages. A complete run of both main scripts, from data ingestion through every figure, remains to be verified.

## KW51

- The release check rebuilt the FE operators from the KW51 model and used the split December archives, January archive and measured modal CSV. The core uses the 200 Hz rail timing grid from the supplied analysis. The separate D1 peak illustration uses the original acquisition times. From 86 recordings, 56 passed the signal checks and 20 matched the axle pattern. This agrees with Figure 2 and differs from the count of 55 in the Section 2.1 text.
- The 916-record numerical fingerprint was verified. The optional raw tracking converter passed a round-trip test using a temporary archive reconstructed from the measured CSV. Testing the exact public `trackedmodes.zip` and the unsplit December archive remains outstanding.
- The sensor and load maps generated from the public FE scripts agreed element by element with the supplied model maps. The five installed strain mappings in the full-field operator agreed within a relative error of 2e-16.
- MATLAB recomputed all E1–E4 fits and scored 52 histories. The 16 correlations in Table 2 and the ten median errors in Table 3 agree at the printed precision. The signed contributions in Figure 9 reconstruct the refitted strains within 1e-7 microstrain.
- The dynamic calculation completed at 6, 12, 25, 50 and 100 modes for all four passages. The time-spacing and noise study passed the baseline replay and Figure 13 checks.
- The track comparison used 14 Track A and 15 Track B passages. The joint blueprint fits ran for E1–E4. The 312 axle perturbations agreed with the original calculations within 1e-12.
- The plot replay produced the full set of 13 PDFs. Figure 2 is a copy of the supplied workflow diagram. The Figure 4 test used the alternative random stream described below.
- The gauge study was exercised on all eight scenarios with 316 held-out records each, using a separate MATLAB-generated test stream. The distributed random inputs were checked independently against the original seeds and dimensions. The eight scenario files preserve all 43 arrays of the original design and were checked element by element. Rechecking Table 1 with those exact inputs and rerunning the optional 144-site search remain outstanding. The test stream is excluded from the release.

### Table 4 benchmark

Two MATLAB checks covered the five models. The first refitted CS using the earlier development inputs. The second started with the 86 train records, rebuilt the FE operators, developed the bearing models on D1–D16 and recomputed the predictions for E1–E4. The benchmark scored 16 held-out response histories using identical evaluation times for the five models. All ten median errors agreed with the manuscript at two decimal places in both checks. Both bearing variants used the channel-specific noise levels and the 0.20 s sampling interval of their corresponding probabilistic models. The regenerated scores are checked by `KW51/check_table4.m`. The four-bearing strain median is close to a rounding boundary (5.2050028% on the fresh run). Compare the unrounded CSV if a different numerical platform changes its last printed digit.

### Table 5 rounding

The original six-mode dynamic result for Leuven C is 24.3247137% and the independent MATLAB rebuild gave 24.3247006%. Both round to **24.32%**. The reviewed table displays **24.33%**. The code keeps the computed values, and the manuscript comparison therefore flags this row. The other eleven entries agree at two decimal places. Small numerical differences are expected when reassembling the FE model.

## Garather Bach

The release check rebuilt the combined FE model and prepared 36 reference records. After development on the 12 weighed passages, the 79-mode fits for 2025 run 04 converged for both layouts. With modal correction, the largest change at the stopping step was 0.051 kN for two bearings and 0.088 kN for three bearings, both below the 0.1 kN threshold. This check covers one evaluation train. The original package checks below document additional tests.

- The data inventory, all 36 reference records, the 84-state shaker ensemble and both bearing developments at 79 modes were checked. The model update gave 6.53534 and 8.76083 Hz, with modal assurance criteria of 0.99911 and 0.99853. Both normalisations of the mode shapes were plotted.
- The spring-free nominal FE model gave 1.673 mm and 5.493 GN m². The corresponding updated model gave 1.601 mm and 5.739 GN m², which reproduce Table 6. The static check removes the upper-flange springs only for this calculation.
- Both bearing models completed 79-mode predictions with and without correction for 2025 runs 04, 12 and 22. The two-bearing zero-motion comparison also completed at its original 25 Hz cutoff and at 79 modes for run 04.
- Laser processing recovered 20 usable BA and 19 usable BB records. The estimated time shifts were +0.4225 s for runs 04 and 12 and +0.415 s for run 22. Figures 18–20 were drawn using the three example runs. The synchronous plotting test used only their six laser records. The full script scores all 39.
- Figure 17 passed a separate rendering check using the original mode summary. That summary is excluded from the package. The main script calculates it from the passage fits. The full sweep over 24 validation passages, the aggregate scores and the optional four-model train comparison still need a full rerun.

## How to verify a new run

Run `verify_package` just after extraction. It compares the files against `SHA256SUMS.txt` and ignores extra files. Use the bridge-specific input checks in the README. After a full run, execute `compare_manuscript('KW51')` or `compare_manuscript('GB')` from the package root. The command displays the maximum absolute difference within each group of values, in the same units as the paper. Reported values are used only for comparison and never as fitting targets.
