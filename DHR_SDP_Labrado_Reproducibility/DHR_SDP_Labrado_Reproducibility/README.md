# DHR-SDP monthly rainfall forecasting — LABRADO

Demonstration of direct, single-origin multi-step forecasting with a fixed trend and 12-, 6- and 4-month harmonic structure. Run `DHR_SDP_Labrado_Forecast.m` in MATLAB with the original `sdp` estimation routine and its dependencies on the MATLAB path. The SDP routine is not included in the supplied source files and must be obtained separately before execution.

## Configuration
- `forecast_origin`: last available monthly index (default 276).
- `forecast_horizon`: number of future months (default 24).
- `calibration_window`: length of the historical window including the origin (default 276).

The default forecasts indices 277–300. Each lead h uses calibration targets from origin-window+1+h through origin and climate predictors lagged by h, giving window-h aligned samples. All forecasts are generated from a single forecast origin, with independent model calibration for each lead time, without incorporating rainfall observations beyond that origin into the calibration process. The forecast uses the climate predictors at the origin and deterministic harmonic bases at the target month. Held-out rainfall is used only for evaluation. Forecast targets must fall within the released data (324 months). The script reports modified KGE (2012), RMSE, bias and correlation; KGE is undefined for unsuitable samples. Results are exported to CSV and MAT files.

## Input data
All nine input files retain the first 324 of 372 monthly rows; the final 48 rows are excluded. Assuming the original record starts January 1980, the released period is January 1980–December 2006. The script retains the original selected predictor indices and SDP settings.

This is a retrospective demonstration conditional on the previously established model structure and predictor selection. Truncating the supplied inputs does not establish that the upstream preprocessing, decomposition or predictor selection excluded later observations. It does not reproduce the full manuscript evaluation. Confirm permission to distribute the rainfall subset and other inputs before public release. MATLAB/SDP numerical execution has not been verified in the preparation environment.
