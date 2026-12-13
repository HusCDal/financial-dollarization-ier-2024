function [er, out] = eval_scatter_moments(xx, base_model, nn, opts)
% EVAL_SCATTER_MOMENTS Simulate cross-country scatter moments across shock volatilities.
%
% Purpose:
%   Refactored replacement for legacy `scattererror.m`. Draws `nn`
%   synthetic economies with log-normally dispersed shock volatilities
%   `(sigma_x, sigma_z, sigma_Rf)`, solves each economy's 3rd-order
%   stochastic steady state and 5000-period time series (pre-drawing the
%   shared shock matrix once outside the loop), and computes cross-country
%   correlations among deposit dollarization, credit dollarization,
%   interest-rate spread, and real exchange rate-output correlation.
%
% Inputs:
%   xx         [1x3 double] - Log-normal volatility dispersion scales for
%                             [sigma_x, sigma_z, sigma_Rf].
%   base_model [struct]     - Compiled model struct.
%   nn         [double]     - Number of simulated cross-country economies (e.g., 150).
%   opts       [struct]     - Optional settings:
%                             .burn          (default: 2000)
%                             .T_sim         (default: 5000)
%                             .seed_cross    (default: 2020)
%                             .seed_sim      (default: 2014)
%                             .lambda_hp     (default: 16, matching legacy scattererror)
%
% Outputs:
%   er  [1x3 double] - Target cross-country correlation residuals.
%   out [struct]     - Struct with arrays `.Deporat`, `.corrSY`, `.corrSC`,
%                      `.Crerat`, `.Spreads`, `.CreDoll`, `.DepoDoll`.

    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts, 'burn'),       opts.burn       = 2000; end
    if ~isfield(opts, 'T_sim'),      opts.T_sim      = 5000; end
    if ~isfield(opts, 'seed_cross'), opts.seed_cross = 2020; end
    if ~isfield(opts, 'seed_sim'),   opts.seed_sim   = 2014; end
    if ~isfield(opts, 'lambda_hp'),  opts.lambda_hp  = 16;   end

    p0 = base_model.params;
    id = base_model.idx.endo;

    rng(opts.seed_cross);
    xlist = p0.sigma_x  * exp(randn(nn, 1) * xx(1));
    zlist = p0.sigma_z  * exp(randn(nn, 1) * xx(2));
    Rlist = p0.sigma_Rf * exp(randn(nn, 1) * xx(3));

    % Pre-draw the shared simulation shock matrix once outside the loop
    rng(opts.seed_sim);
    shock_mat = randn(opts.T_sim, base_model.M_.exo_nbr);

    Deporat  = nan(1, nn);
    Crerat   = nan(1, nn);
    Spreads  = nan(1, nn);
    corrSY   = nan(1, nn);
    corrSC   = nan(1, nn);
    CreDoll  = nan(1, nn);
    DepoDoll = nan(1, nn);

    for i = 1:nn
        upd = struct('sigma_z', zlist(i), 'sigma_x', xlist(i), 'sigma_Rf', Rlist(i));
        [m_i, info] = hhdoll.model.resolve(base_model, upd);
        if info(1) > 0
            continue;
        end

        ss = hhdoll.sim.stochastic_steady_state(m_i, opts.burn);
        ds = ss(id.d);
        fs = ss(id.f);
        Spreads(i) = ss(id.Spread);
        Deporat(i) = fs / (ds + fs);

        Lds = ss(id.L_d);
        Lfs = ss(id.L_f);
        th  = ss(id.theta);
        Ns  = ss(id.N);
        bf_ss = (Lfs - 1) * Ns * th;
        bl_ss = (Lds - 1) * Ns * (1 - th);
        Crerat(i) = bf_ss / (bf_ss + bl_ss);

        yy1 = hhdoll.sim.simulate_pruned3(m_i, ss, shock_mat);
        if ~any(isnan(yy1(:)))
            Y  = yy1(id.Y, :);
            C  = yy1(id.C, :);
            S  = yy1(id.S, :);
            P  = yy1(id.P, :);
            f  = yy1(id.f, :);
            d  = yy1(id.d, :);
            Ld = yy1(id.L_d, :);
            Lf = yy1(id.L_f, :);
            theta = yy1(id.theta, :);

            bf_t = (Lf - 1) .* theta;
            bL_t = (Ld - 1) .* (1 - theta);
            CreDoll(i)  = mean(bf_t ./ (bf_t + bL_t));
            DepoDoll(i) = mean(f ./ (f + d));

            [~, Yc]  = hhdoll.utils.hp_filter(log(Y ./ P), opts.lambda_hp);
            [~, Cc]  = hhdoll.utils.hp_filter(log(C),      opts.lambda_hp);
            [~, SPc] = hhdoll.utils.hp_filter(log(S ./ P), opts.lambda_hp);

            corrSY(i) = hhdoll.utils.corr_vec(Yc, SPc);
            corrSC(i) = hhdoll.utils.corr_vec(Cc, SPc);
            if any(isnan(Yc .* Cc .* SPc))
                Deporat(i) = nan;
            end
        end
    end

    c1 = hhdoll.utils.corr_vec(Deporat, corrSY);
    c2 = hhdoll.utils.corr_vec(Deporat, Crerat);
    c3 = hhdoll.utils.corr_vec(Deporat, Spreads);

    er = [c1 + 0.5, c2 - 0.42, c3 - 0.7];
    out = struct( ...
        'Deporat',  Deporat, ...
        'corrSY',   corrSY, ...
        'corrSC',   corrSC, ...
        'Crerat',   Crerat, ...
        'Spreads',  Spreads, ...
        'CreDoll',  CreDoll, ...
        'DepoDoll', DepoDoll);
end
