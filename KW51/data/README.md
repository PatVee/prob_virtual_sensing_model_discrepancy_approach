# KW51 input checklist

Use the [KW51 monitoring data, Maes and Lombaert, version 1.0](https://doi.org/10.5281/zenodo.3745914). The monitoring data are distributed under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The bridge model and Stabil are separate inputs. See [model/README.md](model/README.md) for the required release and folder names.

## Train records

Copy the following two original archives into **this directory**. Retain the filenames. Do not unpack the train archives or mix other months into this directory.

- `traindata_201912.zip`
- `traindata_202001.zip`

A split copy of December in `traindata_201912_part1.zip` and `traindata_201912_part2.zip` is also accepted if it contains the same unaltered MAT members. Supply either the single December archive or both split files.

Each train member is a `traindata_YYYYMMDD_HHMMSS.mat` file. The code reads the published `predat_sg` and `predat_d` structures, with `labels`, `tdata`, `fs` and `sdn` fields. Keep the original timestamps and units. The code converts strain to microstrain and displacement in metres to millimetres.

| Role | Channel labels |
|---|---|
| Rail strains | `sgRAAB`, `sgRAAL`, `sgRABB`, `sgRABL` |
| Reference strains R1–R3 | `sgBD1011A`, `sgBD1415A`, `sgBD2728A` |
| Target strains T1 and T2 | `sgBD1718C`, `sgBD2324C` |
| Leuven displacements A and C | `dABLA`, `dABLC` |

## Measured modal records

Supply **one** of these inputs. The reader prefers the CSV if both formats are present.

- Original `trackedmodes.zip` from the monitoring data, containing `trackedmodes/trackedmodes.mat`. The extracted MAT file may also be placed here or in `trackedmodes/`.
- The study's `modal_samples.csv`, containing six rows for each of the 916 joint hourly records, 5,496 rows in total.

For the original archive, the converter takes the 1,464 hourly observations from 1 October through 30 November 2019. It selects records where the six tracked frequencies and damping ratios are simultaneously valid, converts damping from percent to a fraction and checks all timestamps and values against the study's numerical fingerprint. The selected records run from `20191001_020000` to `20191130_230000` and have gaps where at least one mode was missing. The reader rejects any other set. The archive is opened in a temporary directory, which MATLAB removes on return.

For an existing CSV, use the following comma-separated headers.

```text
sample_id,fe_mode,frequency_Hz,damping_ratio,tracked_mode
```

Use chronological `yyyymmdd_HHMMSS` identifiers and one record per FE mode per hour. Frequencies are positive and in Hz. Damping ratios are dimensionless and between 0 and 0.1. The last column is optional. Tracked modes 1, 2, 3, 4, 5, 6 map to FE modes **1, 2, 3, 5, 4, 6** in that order. Preserve the measured precision.

The study CSV has SHA-256 `eca371a0e316417b4e8d1683714a08110ad554ca3739473a1e7ae6d2d23612d2`. Different line endings or numeric formatting can change the file hash. The reader also checks numerical identity to 1e-9 Hz and 1e-11 damping ratio in `src/kw_modal_fingerprint.m`.

Run `kw_run('check')` in the parent folder before starting the full study. This verifies the model interface, file list, measured modal records and numerical integration. Train member integrity and passage eligibility are checked during the full run.
