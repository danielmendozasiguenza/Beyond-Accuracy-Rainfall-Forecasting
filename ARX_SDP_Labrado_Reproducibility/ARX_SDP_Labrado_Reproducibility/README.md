# ARX-SDP monthly rainfall forecasting — LABRADO

Demonstration of direct–recursive (DirRec), single-origin multi-step forecasting using 11 autoregressive terms and 17 climate predictors. Run `ARX_SDP_Labrado_Forecast.m` in MATLAB with the original `sdp` estimation routine and its dependencies on the MATLAB path. The SDP routine is not included and must be obtained separately. The script also requires `lagmatrix` (Econometrics Toolbox) and MATLAB support for local functions in scripts.

## Configuration
- `forecast_origin`: last available monthly index (default 276).
- `forecast_horizon`: number of future months (default 24).
- `calibration_window`: length of the historical window including the origin (default 276).

The default forecasts indices 277–300. All forecasts are generated from a single forecast origin, with independent model calibration for each lead time, without incorporating rainfall observations beyond that origin into the calibration process. Previously predicted rainfall values are used recursively as autoregressive inputs, but never for calibration. Climate predictors are lagged by the corresponding lead time during calibration; forecasting uses their values at the origin. The original lagged SDP design is retained, with leading missing values passed to the SDP routine. The number of fully aligned historical rows is window minus the maximum of the autoregressive order and lead time. Held-out rainfall is used only for evaluation. Forecast targets must fall within the released dataset (324 months).

The script reports modified KGE (2012), RMSE, bias and correlation, and exports results to CSV and MAT files. KGE is undefined for unsuitable samples.

## Input data
- `rainfall_observations.dat`: monthly rainfall observations.
- `climate_predictors_monthly.dat`: 17 monthly climate predictor columns in their original order.

Both files retain the first 324 of 372 monthly rows; the final 48 rows are excluded. Assuming the original record starts January 1980, the released period is January 1980–December 2006. The original autoregressive order and SDP settings are retained.

This is a retrospective demonstration conditional on the previously established model structure and predictor configuration. Truncating the supplied inputs does not establish that upstream preprocessing or model identification excluded later observations. It does not reproduce the full manuscript evaluation. Confirm permission to distribute the rainfall subset and other inputs before public release. MATLAB/SDP numerical execution has not been verified in the preparation environment.
