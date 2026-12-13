function fdr = fold_dr(M_, dr)
% FOLD_DR Fold symmetric columns of Dynare 2nd- and 3rd-order decision rules.
%
% Purpose:
%   Exploits exact permutation symmetry in polynomial monomials
%   (y kron y, u kron u, y kron y kron y, u kron u kron u, y kron y kron u,
%   y kron u kron u) to compress decision-rule column dimensions by ~5x
%   (e.g., 17^3 = 4913 -> C(19,3) = 969) with zero approximation error.
%   Folding matrices are cached in persistent memory keyed by (nspred, nexo).
%
% Inputs:
%   M_ [struct] - Dynare model metadata struct.
%   dr [struct] - Dynare 3rd-order decision rule struct.
%
% Outputs:
%   fdr [struct] - Folded decision-rule struct containing compressed full
%                  and state-only (`_p`) matrices plus monomial index maps.

    n = M_.nspred;
    q = M_.exo_nbr;
    ipred = M_.nstatic + (1:n);

    maps = get_folding_maps(n, q);

    fdr = struct();
    fdr.n         = n;
    fdr.q         = q;
    fdr.nendo     = M_.endo_nbr;
    fdr.order_var = dr.order_var;
    fdr.ipred     = ipred;
    fdr.ys_ord    = dr.ys(dr.order_var);
    fdr.maps      = maps;

    % Full 36-row folded matrices
    fdr.ghx     = dr.ghx;
    fdr.ghu     = dr.ghu;
    fdr.ghs2    = dr.ghs2;
    fdr.ghxx    = dr.ghxx;               % kept unfolded for asymmetric kron(Y1, Y2)
    fdr.ghxx_f  = dr.ghxx  * maps.F2;    % nendo x n*(n+1)/2
    fdr.ghxu    = dr.ghxu;               % nendo x (n*q)
    fdr.ghuu_f  = dr.ghuu  * maps.G2;    % nendo x q*(q+1)/2
    fdr.ghxxx_f = dr.ghxxx * maps.F3;    % nendo x C(n+2, 3)
    fdr.ghuuu_f = dr.ghuuu * maps.G3;    % nendo x C(q+2, 3)
    fdr.ghxxu_f = dr.ghxxu * maps.F21;   % nendo x (n*(n+1)/2 * q)
    fdr.ghxuu_f = dr.ghxuu * maps.F12;   % nendo x (n * q*(q+1)/2)
    fdr.ghxss   = dr.ghxss;
    fdr.ghuss   = dr.ghuss;

    % State-only (ipred) slices for inner-loop propagation (17 rows instead of 36)
    fdr.ghx_p     = fdr.ghx(ipred, :);
    fdr.ghu_p     = fdr.ghu(ipred, :);
    fdr.half_s2_p = 0.5 * fdr.ghs2(ipred);
    fdr.ghxx_p    = fdr.ghxx(ipred, :);
    fdr.ghxx_fp   = fdr.ghxx_f(ipred, :);
    fdr.ghxu_p    = fdr.ghxu(ipred, :);
    fdr.ghuu_fp   = fdr.ghuu_f(ipred, :);
    fdr.ghxxx_fp  = fdr.ghxxx_f(ipred, :);
    fdr.ghuuu_fp  = fdr.ghuuu_f(ipred, :);
    fdr.ghxxu_fp  = fdr.ghxxu_f(ipred, :);
    fdr.ghxuu_fp  = fdr.ghxuu_f(ipred, :);
    fdr.ghxss_p   = fdr.ghxss(ipred, :);
    fdr.ghuss_p   = fdr.ghuss(ipred, :);
end

function maps = get_folding_maps(n, q)
    persistent cache
    if isempty(cache)
        cache = struct();
    end
    key = sprintf('n%d_q%d', n, q);
    if isfield(cache, key)
        maps = cache.(key);
        return;
    end

    % 1. Symmetric pairs for n states: 1 <= i <= j <= n
    [p2_a, p2_b, pair_mat, F2] = build_pair_map(n);
    M2 = numel(p2_a);

    % 2. Symmetric pairs for q shocks: 1 <= r <= s <= q
    [u2_a, u2_b, upair_mat, G2] = build_pair_map(q);
    Q2 = numel(u2_a);

    % 3. Symmetric triples for n states: 1 <= i <= j <= k <= n
    [p3_pair, p3_c, F3] = build_triple_map(n, pair_mat);

    % 4. Symmetric triples for q shocks: 1 <= r <= s <= t <= q
    [u3_pair, u3_c, G3] = build_triple_map(q, upair_mat);

    % 5. Fold kron(Y1, kron(Y1, U)): (n^2 * q) -> (M2 * q)
    rows_21 = zeros(n * n * q, 1);
    cols_21 = zeros(n * n * q, 1);
    ptr = 0;
    for i = 1:n
        for j = 1:n
            p = pair_mat(i, j);
            for r = 1:q
                ptr = ptr + 1;
                rows_21(ptr) = ((i - 1) * n + (j - 1)) * q + r;
                cols_21(ptr) = (p - 1) * q + r;
            end
        end
    end
    F21 = sparse(rows_21, cols_21, 1, n * n * q, M2 * q);

    % 6. Fold kron(kron(Y1, U), U): (n * q^2) -> (n * Q2)
    rows_12 = zeros(n * q * q, 1);
    cols_12 = zeros(n * q * q, 1);
    ptr = 0;
    for i = 1:n
        for r = 1:q
            for s = 1:q
                p = upair_mat(r, s);
                ptr = ptr + 1;
                rows_12(ptr) = ((i - 1) * q + (r - 1)) * q + s;
                cols_12(ptr) = (i - 1) * Q2 + p;
            end
        end
    end
    F12 = sparse(rows_12, cols_12, 1, n * q * q, n * Q2);

    maps = struct( ...
        'M2', M2, 'Q2', Q2, 'M3', numel(p3_c), 'Q3', numel(u3_c), ...
        'p2_a', p2_a, 'p2_b', p2_b, 'u2_a', u2_a, 'u2_b', u2_b, ...
        'p3_pair', p3_pair, 'p3_c', p3_c, 'u3_pair', u3_pair, 'u3_c', u3_c, ...
        'F2', F2, 'G2', G2, 'F3', F3, 'G3', G3, 'F21', F21, 'F12', F12);
    cache.(key) = maps;
end

function [a, b, pair_mat, F] = build_pair_map(m)
    M2 = m * (m + 1) / 2;
    a = zeros(M2, 1);
    b = zeros(M2, 1);
    pair_mat = zeros(m, m);
    idx = 0;
    for i = 1:m
        for j = i:m
            idx = idx + 1;
            a(idx) = i;
            b(idx) = j;
            pair_mat(i, j) = idx;
            pair_mat(j, i) = idx;
        end
    end
    rows = zeros(m * m, 1);
    cols = zeros(m * m, 1);
    ptr = 0;
    for i = 1:m
        for j = 1:m
            ptr = ptr + 1;
            rows(ptr) = (i - 1) * m + j;
            cols(ptr) = pair_mat(i, j);
        end
    end
    F = sparse(rows, cols, 1, m * m, M2);
end

function [p_pair, p_c, F] = build_triple_map(m, pair_mat)
    M3 = m * (m + 1) * (m + 2) / 6;
    p_pair = zeros(M3, 1);
    p_c    = zeros(M3, 1);
    tri_id = zeros(m, m, m);
    idx = 0;
    for i = 1:m
        for j = i:m
            p_ij = pair_mat(i, j);
            for k = j:m
                idx = idx + 1;
                p_pair(idx) = p_ij;
                p_c(idx)    = k;
                tri_id(i, j, k) = idx;
            end
        end
    end
    rows = zeros(m^3, 1);
    cols = zeros(m^3, 1);
    ptr = 0;
    for i = 1:m
        for j = 1:m
            for k = 1:m
                s = sort([i, j, k]);
                ptr = ptr + 1;
                rows(ptr) = ((i - 1) * m + (j - 1)) * m + k;
                cols(ptr) = tri_id(s(1), s(2), s(3));
            end
        end
    end
    F = sparse(rows, cols, 1, m^3, M3);
end
