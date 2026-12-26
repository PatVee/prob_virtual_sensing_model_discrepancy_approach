# Garather Bach inputs

Use the Bridge West recordings in the [Rupp et al. dataset, version 1.1.0](https://doi.org/10.5281/zenodo.19046962). Put the following files here or in subfolders. Files inside ordinary ZIP archives are recognised by leaf name. Expand an outer archive if it contains other ZIP files.

| Input | File names or requirements |
| --- | --- |
| LT-W21 and LT-W24 campaigns | `ltw21_1.zip`, `ltw21_2.zip`, `ltw24_1.zip` through `ltw24_4.zip`, or their extracted contents |
| Bridge files | `LTW_ICETD_XX_DT_2022_*.h5` and `LTW_ICETD_XX_DT_2025_*.h5` for the two-digit run numbers in [event_sets.json](../config/event_sets.json) |
| Laser files | `PLSW_ICETD_XX_DT_2025_*.h5` from the LT-W24 campaign, including the `plsw` directory in `ltw24_1.zip` |
| Sensor metadata | `sensors_bridge_LT_W21.csv`, `sensors_bridge_LT_W24.csv` |
| Train protocols | `protocol_WTD_22.csv`, `protocol_WTD_25.csv` |
| Static axle masses | `weights_ICE_TD_2022.csv`, `weights_ICE_TD_2025.csv` |
| Third-party FE routines | An unpacked Stabil toolbox in `Stabil/` beneath this directory |

Only one copy of each recording is needed. A metadata ZIP can have any name, including `New folder (2).zip`. If it already contains weighing files, separate copies are unnecessary. A loose CSV takes precedence over its archived copy. The input check compares file sizes and CRC values and warns if they differ. Resolve any other duplicate files before running.

Each weighing table must contain the original columns `no`, `location_m`, `weight_right_kg` and `weight_left_kg` for the 16 ordered axles. The script sums the two wheel masses and then pairs adjacent axles in bogie order using 9.80665 m/s². Readings are used in kN.

The Stabil folder must contain the standard MATLAB beam, shell and quadrature functions. The check looks recursively for `ke_shell4`, `ke_beam`, `se_shell4`, `gaussq`, `ke_dkt`, `kelcs_beam`, `kelcs_shell4`, `q_dkt`, `selcs_shell4`, `sh_qs4`, `sh_t`, `trans_beam`, `trans_shell4` and `vtrans_solid`. Retain the toolbox's supporting files and folder structure. No global installation is needed.

The two [reduced shaker inputs](../shaker_informed/data/README.md) are included. The train and laser HDF5 files, metadata archives, static weighing and third-party toolbox are supplied by the reader. Run `gb_run('check')` from the GB folder to see missing items.
