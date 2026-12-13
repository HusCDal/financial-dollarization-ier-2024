function [Par_opt, stats, er, exitflag] = calibrate_model(Par0, Targets, base_model)
% CALIBRATE_MODEL Run nonlinear least-squares calibration of the 8-parameter vector.
%
% Purpose:
%   Opt-in full parameter estimation routine (refactored from `SimulModel.m`
%   when `estimate == 1`). Pre-draws the fixed shock sequence once outside
%   the optimization loop and minimizes moment-matching residuals via
%   `lsqnonlin`.
%
% Inputs:
%   Par0       [1x8 double]   - Initial parameter guess.
%   Targets    [table|struct] - Empirical calibration targets.
%   base_model [struct]       - Compiled model struct.
%
% Outputs:
%   Par_opt  [1x8 double] - Optimized parameter vector.
%   stats    [struct]     - Model moments at `Par_opt`.
%   er       [1x9 double] - Residual vector at `Par_opt`.
%   exitflag [double]     - Exit flag from `lsqnonlin`.

    rng(2014);
    shock_mat = randn(2000, base_model.M_.exo_nbr);

    lb = [1e-4, 1e-4, 0.2, 0.9,   0, -2, 0.01, 0.9  ];
    ub = [0.1,  0.1,  10,  0.999, 5,  5, 5,    0.999];

    opts = optimoptions('lsqnonlin', 'TolFun', 1e-5, 'TolX', 1e-5, 'Display', 'iter');
    fun = @(Par) hhdoll.calib.eval_calibration(Par, Targets, base_model, shock_mat, 1000);
    [Par_opt, ~, ~, exitflag] = lsqnonlin(fun, Par0, lb, ub, opts);
    [er, stats] = hhdoll.calib.eval_calibration(Par_opt, Targets, base_model, shock_mat, 1000);
end
