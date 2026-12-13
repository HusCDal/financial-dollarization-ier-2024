function results = main(cfg)
% MAIN Master replication script for the Household Dollarization DSGE paper.
%
% Purpose:
%   Executes the complete paper replication pipeline from a single entry
%   point: compiles `model/simple_model.mod` once into `build/`, then runs
%   steps 01 through 09 in dependency order to reproduce all 7 published
%   LaTeX tables in `output/tables/` and all 26 model PDF figures in
%   `output/figures/` (main text + Online Appendix).
%
% Inputs:
%   cfg [struct] - Optional configuration struct from
%                  `replication/config_replication.m`. If omitted, uses the
%                  default fast deterministic replication settings.
%
% Outputs:
%   results [struct] - Aggregated numerical results and wall-clock timings
%                      for every step (also saved to `build/replication_results.mat`).
%   Files written:
%     - output/tables/*.tex (7 tables)
%     - output/figures/*.pdf (26 figures)
%     - build/replication_results.mat

    t_total = tic;

    % Add repository root and replication/ folder dynamically
    repo_dir = fileparts(mfilename('fullpath'));
    addpath(repo_dir);
    addpath(fullfile(repo_dir, 'replication'));

    if nargin < 1 || isempty(cfg)
        cfg = config_replication();
    end

    % Configure publication graphics defaults
    hhdoll.plot.setup_style();

    fprintf('=================================================================\n');
    fprintf(' Household Dollarization Model - Full Replication Pipeline\n');
    fprintf('=================================================================\n');

    timings = struct();

    % Step 0: Load baseline parameters and compile Dynare model ONCE into build/
    t0 = tic;
    fprintf('[0/9] Compiling Dynare model into build/ ...\n');
    [params, ss_init] = hhdoll.model.default_params(cfg.paths.calib_json);
    base_model = hhdoll.model.compile_model(params, ss_init, cfg.paths.build);
    timings.compile = toc(t0);
    fprintf('      Done in %.2f s (Dynare %s).\n', timings.compile, base_model.dynare_version);

    % Step 1: Calibration parameter & moment tables
    t0 = tic;
    fprintf('[1/9] Generating calibration & target tables ...\n');
    results.step01 = step01_calibration_tables(base_model, cfg);
    timings.step01 = toc(t0);
    fprintf('      Done in %.2f s.\n', timings.step01);

    % Step 2: 15-point leverage calibration grid
    t0 = tic;
    fprintf('[2/9] Preparing 15-point leverage calibration grid ...\n');
    results.step02 = step02_leverage_grid(base_model, cfg);
    timings.step02 = toc(t0);
    fprintf('      Done in %.2f s.\n', timings.step02);

    % Step 3: 5000-period simulation, Leverage_table.tex & simulation plots
    t0 = tic;
    fprintf('[3/9] Running 5000-period simulation & leverage table ...\n');
    results.step03 = step03_simulation_and_table(base_model, cfg);
    timings.step03 = toc(t0);
    fprintf('      Done in %.2f s.\n', timings.step03);

    % Step 4: De-dollarization policy experiments (Benchmark & High Leverage)
    t0 = tic;
    fprintf('[4/9] Running de-dollarization policy counterfactuals & IRFs ...\n');
    results.step04 = step04_policy_experiments(base_model, results.step02, cfg);
    timings.step04 = toc(t0);
    fprintf('      Done in %.2f s.\n', timings.step04);

    % Step 5: 15-panel paper IRFs (e_Rf, e_z, e_x)
    t0 = tic;
    fprintf('[5/9] Computing 15-panel paper IRFs (e_Rf, e_z, e_x) ...\n');
    results.step05 = step05_paper_irfs(base_model, cfg);
    timings.step05 = toc(t0);
    fprintf('      Done in %.2f s.\n', timings.step05);

    % Step 6: Foreign interest rate volatility shock IRFs (45,000 MC draws)
    t0 = tic;
    fprintf('[6/9] Computing volatility-shock IRFs (%d MC draws x 2 regimes) ...\n', cfg.girf.draws_vol);
    results.step06 = step06_volatility_shock_irfs(base_model, cfg);
    timings.step06 = toc(t0);
    fprintf('      Done in %.2f s.\n', timings.step06);

    % Step 7: Low financial friction counterfactual IRFs
    t0 = tic;
    fprintf('[7/9] Running low financial friction counterfactual (mu = 0.011) ...\n');
    results.step07 = step07_low_friction_irfs(base_model, cfg);
    timings.step07 = toc(t0);
    fprintf('      Done in %.2f s (DeltaU = %.4f%%).\n', timings.step07, 100 * results.step07.DeltaU);

    % Step 8: Cross-country comparative statics scatter (150 economies)
    t0 = tic;
    fprintf('[8/9] Simulating 150-economy cross-country scatter plots ...\n');
    results.step08 = step08_cross_country_scatter(base_model, cfg);
    timings.step08 = toc(t0);
    fprintf('      Done in %.2f s.\n', timings.step08);

    % Step 9: Monitoring cost (mu) and welfare (gamma_e, psi, varphi) grids
    t0 = tic;
    fprintf('[9/9] Computing mu-grid and welfare comparative statics ...\n');
    results.step09 = step09_comparative_statics(base_model, results.step02, cfg);
    timings.step09 = toc(t0);
    fprintf('      Done in %.2f s.\n', timings.step09);

    timings.total = toc(t_total);
    results.timings = timings;
    results.base_model_meta = struct( ...
        'dynare_version', base_model.dynare_version, ...
        'steady_state',   base_model.oo_.steady_state, ...
        'params',         base_model.M_.params);

    save(fullfile(cfg.paths.build, 'replication_results.mat'), 'results');

    fprintf('=================================================================\n');
    fprintf(' All 9 steps completed in %.2f seconds.\n', timings.total);
    fprintf(' Tables written to:  %s\n', cfg.paths.output_tables);
    fprintf(' Figures written to: %s\n', cfg.paths.output_figures);
    fprintf('=================================================================\n');
end
