# Data Directory

This folder contains the empirical target moments and saved calibration vectors used by `main.m`.

## Files

- **`Targets.xlsx`**: Quarterly Peruvian calibration targets (1 row × 16 columns) reported in Table 3 and used by `replication/step01_calibration_tables.m` and `replication/step02_leverage_grid.m`.
- **`calibrated_params.json`**: Saved calibration inputs in JSON format:
  - `Par0` (`1×8`): Calibrated parameters (`sigma_z`, `sigma_x`, `psi`, `gamma_e`, `dbar`, `fbar`, `mu_x`, `Omega`) reported in Table 2.
  - `scatter_scales` (`1×3`): Cross-country shock-volatility dispersion scales (`sigma_x_sd`, `sigma_z_sd`, `sigma_Rf_sd`) used in `replication/step08_cross_country_scatter.m`.
  - `leverage_grid`: 15-point leverage calibration grid (`Levgrid` from `1.6` to `3.0` with corresponding `gammagrid`, `dbargrid`, `fbargrid`) used for high-leverage policy counterfactuals (Tables A5–A6, Figure A20) and welfare sensitivity (Figure 16).

## Re-estimating from Scratch

By default, `main.m` loads `calibrated_params.json` for fast replication. To re-run the nonlinear least-squares calibration or leverage-grid solver from scratch, set `cfg.run_calibration = true` or `cfg.run_leverage_grid = true` in `replication/config_replication.m`.
