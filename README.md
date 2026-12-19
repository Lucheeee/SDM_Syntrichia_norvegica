# Species distribution modelling of *Syntrichia norvegica* (Vaud Prealps)

Code and results for the individual SDM report of the SMSB course (University of Lausanne, 2026).

## Content
- `SDM_Syntrichia_norvegica.R` – full workflow: predictor selection (Spearman |r| < 0.7), GLM (stepAIC), GAM (mgcv), Random Forest, AUC-weighted ensemble, repeated 5-fold cross-validation (10 repetitions), projections for 1981–2010, RCP4.5 and RCP8.5 (2070–2099), habitat-area change, spatial block cross-validation (5 km blocks) with the continuous Boyce index, permutation variable importance, and a MESS extrapolation diagnostic for the future climate.
- `results/` – cross-validation metrics, ensemble weights, habitat area change, correlation matrix.
- `figures/` – figures used in the report.

## Data (not included)
Presence/absence data (RECHALP, Collart et al. 2024) and environmental rasters (25 m, EPSG:2056) were provided for the course and are not redistributed here. Rasters are expected in `env/` and the presence/absence table in `data/`, as in the script header.

## Software
R 4.3.3; terra 1.7.65, mgcv 1.9-1, randomForest 4.7-1.2, pROC 1.19.1, MASS 7.3-60. Random seed: 42.

## Reference
Collart, F., Kiebacher, T., Quetsch, M., Broennimann, O., Guisan, A., & Vanderpoorten, A. (2024). Science of The Total Environment, 926, 171741. https://doi.org/10.1016/j.scitotenv.2024.171741

## Additional analyses (sensitivity tests)
- `clamp_test.R` (uses `clamp_part1.R`): re-runs the projections after restricting BIO6 and BIO15 to the range observed at the plots (`results/clamping_test.csv`).
- `results/threshold_sensitivity.csv`: suitable area of the ensemble for classification thresholds 0.10–0.35 (computed from the `proba_ens_*.tif` rasters produced by the main script).
