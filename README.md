# Financial Dollarization in Emerging Markets: An Insurance Arrangement

> **Note:** This repository is a cleaned, modernized (2026) refactoring of the original working MATLAB/Dynare 4.6/5.1 code used for Dalgic (2024), updated for Dynare 7.0 and verified against the original published tables and figures (with AI-assisted code refactoring and documentation).

MATLAB/Dynare replication code for:

> **Dalgic, Husnu C. (2024).** "Financial Dollarization in Emerging Markets: An Insurance Arrangement." *International Economic Review*, 65(3), 1189–1219. DOI: [10.1111/iere.12686](https://doi.org/10.1111/iere.12686)

```bibtex
@article{Dalgic2024FinancialDollarization,
  author  = {Dalgic, Husnu C.},
  title   = {Financial Dollarization in Emerging Markets: An Insurance Arrangement},
  journal = {International Economic Review},
  year    = {2024},
  volume  = {65},
  number  = {3},
  pages   = {1189--1219},
  doi     = {10.1111/iere.12686}
}
```

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

---

## Quick Start

1. Install **MATLAB** (with Optimization Toolbox) and **Dynare** (5.x, 6.x, or 7.x), and add Dynare's `matlab/` folder to your MATLAB path:
   ```matlab
   addpath('C:/dynare/7.0/matlab'); % adjust to your local Dynare path
   ```
2. Open MATLAB in the repository root and run:
   ```matlab
   main
   ```
   All 7 LaTeX tables are written to `output/tables/` and all 26 model PDF figures (main text and Online Appendix) to `output/figures/`.
3. To run the unit tests verifying the steady-state solver, HP filter, and 3rd-order pruned simulator against Dynare's `simult_`:
   ```matlab
   runtests('tests/TestCoreEngine.m')
   ```
   *(You can also call `run('tests/run_all_tests.m')`, which runs `TestCoreEngine.m` automatically and additionally runs `TestGoldenEquivalence.m` if local benchmark files are present.)*

---

## Requirements and Runtime

Tested on Windows 11 with **MATLAB R2026a** (base MATLAB + Optimization Toolbox) and **Dynare 7.0** (compatible with Dynare 5.x and 6.x via `+hhdoll/+model/resolve.m`). No Econometrics, Statistics, or Global Optimization toolboxes are required.

Runs in **~8 minutes** end-to-end on MATLAB + Dynare 7.0 without extra toolboxes:

| Step | Script | Runtime |
| :---: | :--- | :---: |
| 0 | `hhdoll.model.compile_model` (compiles `model/simple_model.mod` into `build/`) | ~2 s |
| 1 | `step01_calibration_tables.m` (`Param_table.tex`, `Target_table.tex`) | ~2 s |
| 2 | `step02_leverage_grid.m` (`build/leverage_grid.mat`) | < 1 s |
| 3 | `step03_simulation_and_table.m` (`Leverage_table.tex` + 9 simulation figures) | ~19 s |
| 4 | `step04_policy_experiments.m` (4 policy tables + 2 IRF figures) | ~18 s |
| 5 | `step05_paper_irfs.m` (3 full 15-panel IRF figures) | ~20 s |
| 6 | `step06_volatility_shock_irfs.m` (volatility-shock IRFs, 45,000 MC draws × 2) | ~101 s |
| 7 | `step07_low_friction_irfs.m` (low-friction counterfactual IRF) | ~7 s |
| 8 | `step08_cross_country_scatter.m` (150-economy cross-country scatter plots) | ~190 s |
| 9 | `step09_comparative_statics.m` ($\mu$ grid and welfare sensitivity figures) | ~98 s |

---

## Published Tables and Figures

### Main Text
| Paper Element | Description | Output File | Script |
| :--- | :--- | :--- | :--- |
| **Table 2** | Internally Estimated Parameters | `output/tables/Param_table.tex` | `replication/step01_calibration_tables.m` |
| **Table 3** | Calibration Targets (Targeted & Untargeted Moments) | `output/tables/Target_table.tex` | `replication/step01_calibration_tables.m` |
| **Table 5** | Benchmark and Policy Economies | `output/tables/Table_Policy.tex` | `replication/step04_policy_experiments.m` |
| **Table 6** | Consequences of a Tax of Dollar Deposits | `output/tables/Table_PolicyChange.tex` | `replication/step04_policy_experiments.m` |
| **Figure 10** *(bottom)* | Model Simulation: Credit and Deposit Dollarization | `output/figures/simi.pdf` | `replication/step03_simulation_and_table.m` |
| **Figure 11** *(bottom)* | Model Simulation: Deposit Dollarization and Spread | `output/figures/simiuip.pdf` | `replication/step03_simulation_and_table.m` |
| **Figure 13** | Impulse Response to Uncertainty Shock | `output/figures/IRFSigma.pdf` | `replication/step06_volatility_shock_irfs.m` |
| **Figure 14** | Impulse Response to Foreign Interest Rate Shock | `output/figures/IrfDollar.pdf` | `replication/step04_policy_experiments.m` |
| **Figure 15** | Impulse Response to Volatility Shock (Benchmark vs. Policy) | `output/figures/IRFSigmaDollar.pdf` | `replication/step06_volatility_shock_irfs.m` |
| **Figure 16** | Welfare Gains for Limiting Dollarization vs. Leverage | `output/figures/gammaDeltaU.pdf` | `replication/step09_comparative_statics.m` |
| **Figure 17(a)** | Welfare Gains: Export Demand Elasticity ($\varphi$) | `output/figures/varphiDeltaU.pdf` | `replication/step09_comparative_statics.m` |
| **Figure 17(b)** | Welfare Gains: Investment Adjustment Costs ($\psi$) | `output/figures/psiDeltaU.pdf` | `replication/step09_comparative_statics.m` |

### Online Appendix & Comparative Statics
| Appendix Element | Description | Output File(s) | Script |
| :--- | :--- | :--- | :--- |
| **Table A1** | Leverage and Default Rates | `output/tables/Leverage_table.tex` | `replication/step03_simulation_and_table.m` |
| **Table A5** | High Leverage and Policy Economies | `output/tables/Table_Policy_HighLev.tex` | `replication/step04_policy_experiments.m` |
| **Table A6** | Consequences of a Tax of Dollar Deposits (High Leverage) | `output/tables/Table_PolicyChange_HighLev.tex` | `replication/step04_policy_experiments.m` |
| **Figure A5** | Dollarization & Spread (Fixed Exchange Rate) | `output/figures/simiSyn2.pdf`, `simiuipSyn2.pdf` | `replication/step03_simulation_and_table.m` |
| **Figure A6** | Trend Deposit & Credit Dollarization and Spread | `output/figures/simiTr.pdf`, `simiuipTr.pdf` | `replication/step03_simulation_and_table.m` |
| **Figure A7** | Dollarization & Spread (Trend Exchange Rate) | `output/figures/simiSyn.pdf`, `simiuipSyn.pdf` | `replication/step03_simulation_and_table.m` |
| **Figure A8** | Trend Exchange Rates | `output/figures/STr.pdf` | `replication/step03_simulation_and_table.m` |
| **Figure A12** | Dollarization and Spread vs. Monitoring Costs ($\mu$) | `output/figures/CreditMu.pdf`, `DepostiMu.pdf`, `SpreadMu.pdf` | `replication/step09_comparative_statics.m` |
| **Figure A14** | Foreign Interest Rate Shock in Low Financial Frictions | `output/figures/IrfNoFin.pdf` | `replication/step07_low_friction_irfs.m` |
| **Figure A17** | Impulse Response to Technology Shock ($e_z$) | `output/figures/irfz.pdf` | `replication/step05_paper_irfs.m` |
| **Figure A18** | Impulse Response to Export Shock ($e_x$) | `output/figures/irfx.pdf` | `replication/step05_paper_irfs.m` |
| **Figure A19** | Impulse Response to Foreign Interest Rate Shock ($e_{Rf}$) | `output/figures/irfRf.pdf` | `replication/step05_paper_irfs.m` |
| **Figure A20** | Foreign Interest Rate Shock (High Leverage) | `output/figures/IrfDollarHighLev.pdf` | `replication/step04_policy_experiments.m` |
| **Cross-Country Model Scatter** | Model Comparative Statics Across Shock Volatilities | `output/figures/CorrDepo.pdf`, `CreDepo.pdf`, `SpreadDepo.pdf` | `replication/step08_cross_country_scatter.m` |

*(Empirical figures and tables in Section 2—Table 1, Figures 1–7, Figure 12, and the empirical panels of Figures 10–11—come from the separate empirical dataset; see Data Sources below.)*

---

## Repository Structure

```text
.
├── main.m                      # Master script running Steps 01-09
├── model/
│   └── simple_model.mod        # Dynare 3rd-order DSGE model
├── +hhdoll/                    # Core model, solver, simulation, and plotting package
│   ├── +model/                 # Parameter defaults, setter, steady state, Dynare wrapper
│   ├── +sim/                   # Stochastic steady state, 3rd-order simulator, GIRF engine
│   ├── +calib/                 # Calibration, leverage-grid, and scatter routines
│   ├── +utils/                 # Path resolver, HP filter, correlation, LaTeX writer
│   └── +plot/                  # Figure styling, PDF export, IRF panel plotters
├── replication/                # Paper-specific replication scripts and config
│   ├── config_replication.m    # Paths, seeds, horizons, and opt-in estimation flags
│   └── step01_*.m ... step09_*.m
├── data/
│   ├── Targets.xlsx            # Peruvian empirical target moments (Table 3)
│   ├── calibrated_params.json  # Calibrated Par0, scatter scales, and leverage grid
│   └── README.md
├── tests/
│   ├── TestCoreEngine.m        # Standalone unit tests
│   ├── TestGoldenEquivalence.m # Optional local regression checks
│   └── run_all_tests.m
├── docs/
│   └── Model_Equations.lyx     # Model equations reference
├── build/                      # (gitignored) Dynare build files and caches
├── output/                     # (gitignored) Generated tables/ and figures/
├── CITATION.cff
├── LICENSE
└── .gitignore
```

---

## Running Counterfactuals with `+hhdoll`

You can call the `+hhdoll` package directly to solve counterfactual parameterizations without editing the replication scripts:

```matlab
addpath(pwd);
[params, ss_init] = hhdoll.model.default_params();
base_model = hhdoll.model.compile_model(params, ss_init);

% Lower monitoring cost (mu = 0.05) with zero steady-state FX deposits
updates = struct('mu', 0.05, 'fbar', 0, 'dbar', params.dbar + params.fbar);
[cf_model, info] = hhdoll.model.resolve(base_model, updates);
assert(info(1) == 0);

ss_cf  = hhdoll.sim.stochastic_steady_state(cf_model, 2000);
irf_cf = hhdoll.sim.compute_girf(cf_model, ss_cf, 'e_Rf', ...
    0.0025 / cf_model.params.sigma_Rf, 40, 2000, struct('seed', 2026));
```

---

## Data Sources and Re-Estimation

- **`data/Targets.xlsx`** holds the 16 Peruvian target moments reported in Table 3. As detailed in Section 4 and Table 3 of the paper, these moments are constructed from:
  - **Central Bank of Peru (BCRP):** Quarterly nominal GDP, investment, net exports, nominal exchange rate, Metropolitan Lima CPI (`2009 = 100`), and dollarization series (`2000Q1–2019Q4`, X13 seasonally adjusted and HP-filtered).
  - **BIS International Debt Securities & Christiano, Dalgic, and Nurbekyan (2021):** Dollar credit-to-deposit ratio (`1.15`) and GDP–exchange rate correlation (`-0.20`).
  - **Ramírez-Rondán (2019) & Christiano et al. (2021):** Peruvian nonfinancial firm leverage (`1.75`, `2000–2014`).
  - **EMBI Global Spreads + Ken French Risk-Free Rate:** AR(1)-GARCH(1,1) estimates for foreign interest rate shocks and volatility (`sigma_Rf`, `sigsigR`, `rho_sig_R`).
- **`data/calibrated_params.json`** stores the calibrated parameter vector (`Par0`), cross-country scatter volatility scales, and 15-point leverage grid. To re-run nonlinear least-squares calibration from scratch instead of using these saved values, set `cfg.run_calibration = true` or `cfg.run_leverage_grid = true` in `replication/config_replication.m`.

---

## Notes for Replicators

- **Random seeds:** All Monte Carlo GIRF steps use fixed RNG seeds defined in `replication/config_replication.m` so repeated runs are deterministic.
- **Dynare 7.0 rounding note (Table A6):** Under Dynare 7.0, 56 of 57 cells across the 7 LaTeX tables match the published tables verbatim; `Total Savings (d+f)` in Table A6 (`Table_PolicyChange_HighLev.tex`) rounds to `2.92%` (`2.9222%`) under Dynare 7.0 compared to `2.91%` in the original Dynare 4.6 run.
- **Preserved filenames:** `DepostiMu.pdf` keeps its original spelling to match manuscript `\includegraphics` paths.
