# Shaker observations

The two tables are reduced measurements from the 2024 and 2025 Bridge West shaker tests in the [Rupp et al. dataset](https://doi.org/10.5281/zenodo.19046962). They preserve the modal identification and screening used in the study. Cite the source data when reusing the observations and check the applicable dataset terms. This package grants no separate rights over the source observations.

- `shaker_modal_fits.csv` lists individual mode fits by year, run and excitation level. Each of the 83 fit records identifies the source ZIP, HDF5 filename and SHA-256 checksum recorded in the shaker inventory. The analysis uses the 72 rows marked accepted. Frequency is in Hz and damping ratio is dimensionless. Mode 1 denotes global bending and mode 2 torsion.
- `stw_spatial_mode_shapes_2025.csv` contains the two measured mode shapes at four girder stations. The longitudinal distances are measured from the first bearing along the FE axis. The FE shapes for the comparison are recalculated during calibration.

The release starts from these tables. It does not refit modal observations from the raw ST-W files. The tables contain no calibrated FE parameters, passage predictions or validation scores.

`src/fe/bw_shaker_ensemble.m` constructs the nominal state using medians at 5 m/s². For 2024, the two modes are paired by recorded run. For 2025, bending and torsion were measured separately, so all pairs at each common level are used. The result has 20 measured pairs and 64 within-level pairs. Each campaign receives half the total probability. Each excitation level receives one third of the campaign weight.
