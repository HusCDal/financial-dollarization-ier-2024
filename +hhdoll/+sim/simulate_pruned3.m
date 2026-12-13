function y_out = simulate_pruned3(model, y0, shocks)
% SIMULATE_PRUNED3 Symmetric-folded vectorized 3rd-order pruned simulator.
%
% Purpose:
%   Simulates one or a batch of B trajectories of the 3rd-order pruned
%   state-space system (Andreasen, Fernandez-Villaverde, & Rubio-Ramirez
%   2018, Formulas 65-66), matching Dynare's `simult_(..., 3)` to machine
%   precision (< 1e-12) while using exact symmetric tensor folding (~5x
%   fewer columns) and BLAS-3 matrix products across B paths.
%
% Inputs:
%   model  [struct] - Resolved model struct containing `.M_` and `.oo_.dr`.
%   y0     [nendo x 1 double] - Initial endogenous state vector in
%                               declaration order.
%   shocks [T x nexo] or [T x nexo x B] double - Exogenous shock paths.
%
% Outputs:
%   y_out  [nendo x (T+1)] (if B==1 & 2D input) or [nendo x (T+1) x B]
%          double - Simulated endogenous trajectories in declaration order.

    fdr = fold_dr(model.M_, model.oo_.dr);
    maps = fdr.maps;

    is_2d = ismatrix(shocks);
    T = size(shocks, 1);
    q = size(shocks, 2);
    if is_2d
        B = 1;
    else
        B = size(shocks, 3);
    end

    if q ~= fdr.q
        error('hhdoll:simulate_pruned3:BadShockDim', ...
            'Expected %d shock columns, got %d.', fdr.q, q);
    end

    n         = fdr.n;
    nendo     = fdr.nendo;
    order_var = fdr.order_var;
    ipred     = fdr.ipred;
    ys_ord    = fdr.ys_ord;
    half_ghs2 = 0.5 * fdr.ghs2;

    ghx     = fdr.ghx;
    ghu     = fdr.ghu;
    ghxx    = fdr.ghxx;
    ghxx_f  = fdr.ghxx_f;
    ghxu    = fdr.ghxu;
    ghuu_f  = fdr.ghuu_f;
    ghxxx_f = fdr.ghxxx_f;
    ghuuu_f = fdr.ghuuu_f;
    ghxxu_f = fdr.ghxxu_f;
    ghxuu_f = fdr.ghxuu_f;
    ghxss   = fdr.ghxss;
    ghuss   = fdr.ghuss;

    p2_a = maps.p2_a; p2_b = maps.p2_b;
    u2_a = maps.u2_a; u2_b = maps.u2_b;
    p3_pair = maps.p3_pair; p3_c = maps.p3_c;
    u3_pair = maps.u3_pair; u3_c = maps.u3_c;
    M2 = maps.M2; Q2 = maps.Q2;
    n2 = n * n; ne = n * q;

    y_ord = zeros(nendo, T + 1, B);
    y0_ord = y0(order_var);
    y_ord(:, 1, :) = repmat(y0_ord, 1, 1, B);

    Y1 = repmat(y0_ord(ipred) - ys_ord(ipred), 1, B);
    Y2 = zeros(n, B);
    Y3 = zeros(n, B);

    for t = 1:T
        if B == 1
            U = shocks(t, :).';
        else
            U = reshape(shocks(t, :, :), q, B);
        end

        % Symmetric folded monomials
        Y_yy  = Y1(p2_a, :) .* Y1(p2_b, :);         % M2 x B (153)
        U_uu  = U(u2_a, :)  .* U(u2_b, :);          % Q2 x B (10)
        Y_yyy = Y_yy(p3_pair, :) .* Y1(p3_c, :);    % M3 x B (969)
        U_uuu = U_uu(u3_pair, :) .* U(u3_c, :);     % Q3 x B (20)

        if B == 1
            Y_yu  = reshape(U * Y1.', ne, 1);
            Y_12  = reshape(Y2 * Y1.', n2, 1);
            Y_2u  = reshape(U * Y2.', ne, 1);
            Y_yyu = reshape(U * Y_yy.', M2 * q, 1);
            Y_yuu = reshape(U_uu * Y1.', n * Q2, 1);
        else
            Y1_1m = reshape(Y1, 1, n, B);
            U_n1  = reshape(U,  q, 1, B);
            Y_yu  = reshape(U_n1 .* Y1_1m, ne, B);
            Y_12  = reshape(reshape(Y2, n, 1, B) .* Y1_1m, n2, B);
            Y_2u  = reshape(U_n1 .* reshape(Y2, 1, n, B), ne, B);
            Y_yyu = reshape(U_n1 .* reshape(Y_yy, 1, M2, B), M2 * q, B);
            Y_yuu = reshape(reshape(U_uu, Q2, 1, B) .* Y1_1m, n * Q2, B);
        end

        Y3_full = ghx * Y3 + ghxx * Y_12 + ghxu * Y_2u ...
            + (1 / 6) * (ghxxx_f * Y_yyy + ghuuu_f * U_uuu ...
            + 3 * (ghxxu_f * Y_yyu + ghxuu_f * Y_yuu + ghxss * Y1 + ghuss * U));
        Y2_full = ghx * Y2 + 0.5 * (ghxx_f * Y_yy + ghuu_f * U_uu + 2 * (ghxu * Y_yu)) + half_ghs2;
        Y1_full = ghx * Y1 + ghu * U;

        y_ord(:, t + 1, :) = ys_ord + Y1_full + Y2_full + Y3_full;

        Y1 = Y1_full(ipred, :);
        Y2 = Y2_full(ipred, :);
        Y3 = Y3_full(ipred, :);
    end

    y_out = zeros(nendo, T + 1, B);
    y_out(order_var, :, :) = y_ord;

    if is_2d
        y_out = reshape(y_out, nendo, T + 1);
    end
end
