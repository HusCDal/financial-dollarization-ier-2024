function [er, stats] = eval_leverage_target(Par, Targets, base_model, burn)
% EVAL_LEVERAGE_TARGET Evaluate 3-moment residuals for leverage grid calibration.
%
% Purpose:
%   Refactored replacement for legacy `CalibreModelLeverage.m`. Resolves
%   the model at candidate `(gamma_e, dbar, fbar)` and computes residuals
%   against target `(Leverage, DepoDoll, CreDoll)` at the stochastic steady
%   state.
%
% Inputs:
%   Par        [1x3 double]   - [gamma_e, dbar, fbar].
%   Targets    [table|struct] - Target Leverage, DepoDoll, and CreDoll.
%   base_model [struct]       - Compiled model struct.
%   burn       [double]       - Optional burn-in length (default: 1000).
%
% Outputs:
%   er    [1x3 double] - Residuals [Leverage, DepoDoll, CreDoll].
%   stats [struct]     - Stochastic steady-state financial ratios.

    if nargin < 4 || isempty(burn)
        burn = 1000;
    end

    updates = struct('gamma_e', Par(1), 'dbar', Par(2), 'fbar', Par(3));
    [model_out, info] = hhdoll.model.resolve(base_model, updates);

    er = nan(1, 3);
    stats = struct('valid', false);
    if info(1) > 0
        return;
    end

    ss = hhdoll.sim.stochastic_steady_state(model_out, burn);
    stats = hhdoll.sim.compute_moments(model_out, ss, []);
    stats.valid = true;

    er = [ ...
        Targets.Leverage - stats.Leverage, ...
        Targets.DepoDoll - stats.DepoDoll, ...
        Targets.CreDoll  - stats.CreDoll];
end
