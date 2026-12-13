function r = corr_vec(x, y)
% CORR_VEC Compute Pearson correlation between two equal-length vectors.
%
% Purpose:
%   Drop-in replacement for Statistics Toolbox corr(x, y) on 1D series
%   using base MATLAB corrcoef() so no optional toolbox is required.
%
% Inputs:
%   x [double] - Numeric vector of length T.
%   y [double] - Numeric vector of length T.
%
% Outputs:
%   r [double] - Scalar Pearson correlation coefficient between x and y.

    R = corrcoef(x(:), y(:));
    r = R(1, 2);
end
