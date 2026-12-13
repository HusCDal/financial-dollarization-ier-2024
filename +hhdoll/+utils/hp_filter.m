function [trend, cycle] = hp_filter(y, lambda)
% HP_FILTER Two-sided Hodrick-Prescott filter via sparse linear solver.
%
% Purpose:
%   Decomposes a time series (or matrix of column series) into HP trend and
%   cyclical components without requiring MATLAB's Econometrics Toolbox.
%   Numerically identical to MATLAB's hpfilter() and Dynare's
%   sample_hp_filter() to machine precision (~1e-14).
%
% Inputs:
%   y      [double] - Vector (1xT or Tx1) or TxN matrix of time series.
%   lambda [double] - Positive scalar smoothing parameter (default: 1600).
%
% Outputs:
%   trend  [double] - Trend component with the same shape as y.
%   cycle  [double] - Cyclical component (y - trend) with the same shape as y.

    if nargin < 2 || isempty(lambda)
        lambda = 1600;
    end
    validateattributes(lambda, {'numeric'}, {'scalar', 'positive', 'finite'});

    was_row = isrow(y);
    if was_row
        y_mat = y(:);
    else
        y_mat = y;
    end

    T = size(y_mat, 1);
    if T < 4
        error('hhdoll:hp_filter:TooShort', 'HP filter requires at least 4 observations.');
    end

    % Build sparse pentadiagonal system: (I + lambda * D2' * D2) * trend = y
    e = ones(T, 1);
    D2 = spdiags([e, -2*e, e], 0:2, T - 2, T);
    A = speye(T) + lambda * (D2' * D2);

    trend = A \ y_mat;
    cycle = y_mat - trend;

    if was_row
        trend = trend';
        cycle = cycle';
    end
end
