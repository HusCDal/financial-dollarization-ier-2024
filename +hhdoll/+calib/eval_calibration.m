function [er, stats, model_out] = eval_calibration(Par, Targets, base_model, shock_mat, burn)
% EVAL_CALIBRATION Evaluate moment-matching calibration residuals for Par0.
%
% Purpose:
%   Refactored replacement for legacy `CalibreModel.m`. Resolves the model
%   at candidate 8-parameter vector `Par`, computes the stochastic steady
%   state and 2000-period simulated moments, and returns the 9-element
%   residual vector against empirical `Targets`.
%
% Inputs:
%   Par        [1x8 double] - [sigma_z, sigma_x, psi, gamma_e, dbar, fbar, mu_x, Omega].
%   Targets    [table|struct] - Empirical calibration targets.
%   base_model [struct]     - Compiled model struct from compile_model().
%   shock_mat  [T x 4]      - Optional pre-drawn shock matrix (default: rng(2014), 2000x4).
%   burn       [double]     - Optional zero-shock burn-in periods (default: 1000).
%
% Outputs:
%   er        [1x9 double] - Moment residuals (NaN vector if model fails to solve).
%   stats     [struct]     - Model steady-state and business-cycle moments.
%   model_out [struct]     - Resolved model struct at `Par`.

    if nargin < 5 || isempty(burn)
        burn = 1000;
    end
    if nargin < 4 || isempty(shock_mat)
        rng(2014);
        shock_mat = randn(2000, base_model.M_.exo_nbr);
    end

    updates = struct( ...
        'sigma_z', Par(1), ...
        'sigma_x', Par(2), ...
        'psi',     Par(3), ...
        'gamma_e', Par(4), ...
        'dbar',    Par(5), ...
        'fbar',    Par(6), ...
        'mu_x',    Par(7), ...
        'Omega',   Par(8));

    [model_out, info] = hhdoll.model.resolve(base_model, updates);
    er = nan(1, 9);
    stats = struct('valid', false);
    if info(1) > 0
        return;
    end

    ss = hhdoll.sim.stochastic_steady_state(model_out, burn);
    yy = hhdoll.sim.simulate_pruned3(model_out, ss, shock_mat);

    mom_opts = struct('lambda_macro', 1600, 'lambda_rer', 16);
    stats = hhdoll.sim.compute_moments(model_out, ss, yy, mom_opts);
    stats.valid = true;
    stats.ss = ss;

    er = [ ...
        Targets.stdY     - stats.stdY, ...
        Targets.stdNX    - stats.stdNX, ...
        Targets.stdI     - stats.stdI, ...
        Targets.Leverage - stats.Leverage, ...
        Targets.sd_RER   - stats.sd_SP, ...
        Targets.DepoDoll - stats.DepoDoll, ...
        Targets.CreDoll  - stats.CreDoll, ...
        Targets.BorRat   - stats.BorRat, ...
        0.1 * (stats.corr - Targets.corr)];
end
