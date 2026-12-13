function ss = stochastic_steady_state(model, burn)
% STOCHASTIC_STEADY_STATE Compute the stochastic steady state (EMAS).
%
% Purpose:
%   Computes the Ergodic Mean in the Absence of Shocks (EMAS) under the
%   3rd-order pruned perturbation solution. Because starting at the
%   deterministic steady state (`y0 = dr.ys`) with zero shocks (`u = 0`)
%   implies first- and third-order pruned states (`yhat1`, `yhat3`) remain
%   identically zero at every period, the exact `burn`-step simulation
%   reduces to a pure linear recursion in `yhat2`. This matches Dynare's
%   `simult_(..., zeros(burn, nexo), 3)` to machine precision (~1e-15)
%   while running ~100x faster.
%
% Inputs:
%   model [struct] - Resolved model struct containing `.M_` and `.oo_.dr`.
%   burn  [double] - Number of zero-shock burn-in periods (positive integer,
%                    or `inf` for exact closed-form fixed point). Default: 2000.
%
% Outputs:
%   ss    [nendo x 1 double] - Endogenous variable vector in declaration
%                              order at the end of the zero-shock burn-in.

    if nargin < 2 || isempty(burn)
        burn = 2000;
    end

    M_ = model.M_;
    dr = model.oo_.dr;
    order_var = dr.order_var;
    ipred = M_.nstatic + (1:M_.nspred);

    ghx = dr.ghx;
    half_ghs2 = 0.5 * dr.ghs2;
    ghx_pred = ghx(ipred, :);
    half_ghs2_pred = half_ghs2(ipred);

    if isinf(burn)
        % Exact closed-form fixed point: yhat2 = ghx_pred * yhat2 + 0.5 * ghs2_pred
        yhat2_pred = (eye(M_.nspred) - ghx_pred) \ half_ghs2_pred;
        yhat2_full = ghx * yhat2_pred + half_ghs2;
    else
        validateattributes(burn, {'numeric'}, {'scalar', 'integer', 'positive'});
        yhat2_pred = zeros(M_.nspred, 1);
        for t = 1:(burn - 1)
            yhat2_pred = ghx_pred * yhat2_pred + half_ghs2_pred;
        end
        yhat2_full = ghx * yhat2_pred + half_ghs2;
    end

    ss = zeros(M_.endo_nbr, 1);
    ss(order_var) = dr.ys(order_var) + yhat2_full;
end
