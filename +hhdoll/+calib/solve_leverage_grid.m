function grid_out = solve_leverage_grid(base_model, Targets, Levgrid)
% SOLVE_LEVERAGE_GRID Calibrate (gamma_e, dbar, fbar) across a leverage grid.
%
% Purpose:
%   Refactored replacement for legacy `FindLeverage.m`. Solves for
%   `(gamma_e, dbar, fbar)` at each target leverage point in `Levgrid`
%   using warm-started `lsqnonlin`, keeping deposit and credit
%   dollarization aligned with empirical targets.
%
% Inputs:
%   base_model [struct]       - Compiled model struct.
%   Targets    [table|struct] - Empirical targets table containing DepoDoll, CreDoll.
%   Levgrid    [1xN double]   - Optional vector of target leverage values
%                               (default: linspace(1.6, 3, 15)).
%
% Outputs:
%   grid_out [struct] - Struct with fields `.Levgrid`, `.gammagrid`,
%                       `.dbargrid`, `.fbargrid`, and `.resnorm`.

    if nargin < 3 || isempty(Levgrid)
        Levgrid = linspace(1.6, 3, 15);
    end

    nn = numel(Levgrid);
    gammagrid = zeros(1, nn);
    dbargrid  = zeros(1, nn);
    fbargrid  = zeros(1, nn);
    resnorm   = zeros(1, nn);

    lb = [0.8,   0, -2];
    ub = [0.999, 5,  5];
    x0 = [0.98,  2,  1.5];
    opts = optimoptions('lsqnonlin', 'TolFun', 1e-15, 'TolX', 1e-15, 'Display', 'off');

    T_cur = Targets;
    for i = 1:nn
        T_cur.Leverage = Levgrid(i);
        fun = @(Par) hhdoll.calib.eval_leverage_target(Par, T_cur, base_model, 1000);
        [x, val] = lsqnonlin(fun, x0, lb, ub, opts);
        gammagrid(i) = x(1);
        dbargrid(i)  = x(2);
        fbargrid(i)  = x(3);
        resnorm(i)   = val;
        if val < 1e-10
            x0 = x;
        end
    end

    grid_out = struct( ...
        'Levgrid',   Levgrid, ...
        'gammagrid', gammagrid, ...
        'dbargrid',  dbargrid, ...
        'fbargrid',  fbargrid, ...
        'resnorm',   resnorm);
end
