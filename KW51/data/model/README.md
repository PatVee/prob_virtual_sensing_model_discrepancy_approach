# KW51 finite element inputs

Place the following third-party source files beneath this directory. They are inputs to the computation. Keep the providers’ attribution, licence and any accompanying documentation.

- `dependencies/Stabil/` contains the complete MATLAB Stabil 3.1 toolbox, with `asmkm.m`, `getdof.m` and `tconstr.m` directly inside this folder. The developer site is <https://bwk.kuleuven.be/bwm/stabil>. See François et al., *Stabil: an educational Matlab toolbox for static and dynamic structural analysis*, DOI [10.1002/cae.22391](https://doi.org/10.1002/cae.22391).
- `dependencies/official_fe/` contains the October 2025 KW51 bridge model by K. Maes, M. van de Velde and G. Lombaert, KU Leuven. Use the model with the nine-argument `model_kw51` function, including the retrofit-box options. Download [model version 1.0](https://doi.org/10.5281/zenodo.17366772), released under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/), and keep the model's own readme. Copy `model_kw51.m`, `xrail_2_P.m` and `select_sensors.m` from the same model release. Leave the source files unmodified. Keep any other supporting functions in place.

Do not merge the two folders. The input files are read locally. Do not copy previously fitted predictions into this directory. The scripts assemble the stiffness and mass matrices and compute the static influences and modal projections from the model at run time.

The supplied KU Leuven routines generate `sensor_definition.mat` and `plate_areas.mat` under `results/FE/`. No previously generated MAT file is needed. The figure-opening callback in `src/fe_setup/` is active only during FE setup. For an existing installation with both MAT files and no `select_sensors.m`, the code can copy those files into its working folder.

The analysis uses the post-retrofit case with the additional mass enabled, the drawing-based support transformation, no longitudinal spring at Leuven and the original stiffness factors. It separately evaluates movement at Leuven and movement at both ends.
