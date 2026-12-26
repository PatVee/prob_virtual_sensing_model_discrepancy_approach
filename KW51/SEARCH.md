# Optional KW51 gauge selection

Run `main_KW51` first. The ordinary `kw_run('extras')` analysis evaluates the paper’s fixed layouts. To repeat the search from the training records, run the following command from the KW51 folder.

```matlab
kw_reselect
```

This optional calculation is expensive. The three-gauge step alone evaluates 487,344 candidate layouts. The MATLAB implementation uses batched matrix inversions and reuses scores for repeated layouts.

## Selection rule

The 284 strain sections include both faces of each complete girder element between the bearing lines. At each physical location the first element face is a candidate, except at Leuven where the inward face is used. This yields 144 candidate sites.

For each train design, the sum of the selected sites’ information matrices plus the identity gives the posterior precision. The inverse gives the covariance. Projecting it onto each section gives the expected mean squared strain error. Four designs are averaged on each track separately. The design score is the square root of the largest of these averages across the two tracks and all 284 sections. Only the 600 training modal records determine this score. The later validation on 316 withheld records can give a different RMSE.

- For one to three gauges, all layouts on the 144-site grid are scored.
- For four to six gauges, the initial search scores all layouts on a smaller grid. The grid uses the nearest site on each girder to each of ten anchors, including the two ends of the span. It retains the installed sites and removes other anchors within one metre of them on the same girder.
- The two best enumerated layouts start the refinement. From two gauges onward, the best addition to the previous selection supplies a third start. Duplicate starts are removed. Each step tests every single-gauge replacement on the full grid. A search ends after 35 steps or when no replacement improves the score by more than 1e-9. For four to six gauges this procedure gives the best layout found without guaranteeing a global minimum.

## Output files

The layout study writes the following CSVs to its output directory.

| File | Contents |
| --- | --- |
| `search_candidates.csv` | All target sections, girder labels, distance from Leuven, element face and membership of both grids |
| `search_trace.csv` | Number of layouts enumerated, score before and after refinement, number of starts and distinct evaluations for each gauge count |
| `search_layouts.csv` | The empty, installed and six selected layouts with their training scores |

Section IDs are one-based indices into the filtered 284-section table. Distances are in metres and scores in microstrain. Use `search_candidates.csv` to map section IDs to physical locations.
