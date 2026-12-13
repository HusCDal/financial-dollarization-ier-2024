function stats = compute_moments(model, ss, yy, opts)
% COMPUTE_MOMENTS Compute steady-state ratios and HP-filtered cycle moments.
%
% Purpose:
%   Centralizes extraction of financial dollarization ratios, leverage,
%   business-cycle volatilities, and cross-correlations from a stochastic
%   steady state `ss` and simulated path `yy`, eliminating duplicate
%   extraction logic across calibration and replication scripts.
%
% Inputs:
%   model [struct] - Resolved model struct containing `.idx`.
%   ss    [nendo x 1 double] - Stochastic steady state vector.
%   yy    [nendo x T double] - Simulated path (may be empty if only SS ratios needed).
%   opts  [struct]           - Optional smoothing settings:
%                              .lambda_macro (default: 1600)
%                              .lambda_rer   (default: 16, matching legacy CalibreModel)
%
% Outputs:
%   stats [struct] - Struct of steady-state ratios (Leverage, DepoDoll,
%                    CreDoll, BorRat, bf, bl) and, when `yy` is non-empty,
%                    business-cycle moments (stdY, stdC, stdI, stdNX, sd_SP,
%                    sd_Depo, sd_Cre, corr, corrYNX, corrIY, corrINX, corrCS,
%                    corrDepCre).

    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts, 'lambda_macro'), opts.lambda_macro = 1600; end
    if ~isfield(opts, 'lambda_rer'),   opts.lambda_rer   = 16;   end

    id = model.idx.endo;
    Lds    = ss(id.L_d);
    Lfs    = ss(id.L_f);
    thetas = ss(id.theta);
    Ns     = ss(id.N);
    ds     = ss(id.d);
    fs     = ss(id.f);

    bfs = (Lfs - 1) * thetas * Ns;
    bls = (Lds - 1) * (1 - thetas) * Ns;

    stats = struct();
    stats.Lds      = Lds;
    stats.Lfs      = Lfs;
    stats.thetas   = thetas;
    stats.Ns       = Ns;
    stats.ds       = ds;
    stats.fs       = fs;
    stats.bfs      = bfs;
    stats.bls      = bls;
    stats.Leverage = Lds * (1 - thetas) + Lfs * thetas;
    stats.DepoDoll = fs / (ds + fs);
    stats.CreDoll  = bfs / (bfs + bls);
    stats.BorRat   = bfs / fs;

    if nargin < 3 || isempty(yy)
        return;
    end

    Y     = yy(id.Y, :);
    C     = yy(id.C, :);
    NX    = yy(id.NX, :);
    I     = yy(id.I, :);
    S     = yy(id.S, :);
    P     = yy(id.P, :);
    f     = yy(id.f, :);
    d     = yy(id.d, :);
    Ld    = yy(id.L_d, :);
    Lf    = yy(id.L_f, :);
    theta = yy(id.theta, :);

    bf       = (Lf - 1) .* theta;
    bL       = (Ld - 1) .* (1 - theta);
    CreDoll  = bf ./ (bf + bL);
    DepoDoll = f ./ (f + d);

    [~, Yc]   = hhdoll.utils.hp_filter(log(Y ./ P), opts.lambda_macro);
    [~, Cc]   = hhdoll.utils.hp_filter(log(C),      opts.lambda_macro);
    [~, NXc]  = hhdoll.utils.hp_filter(NX ./ Y,     opts.lambda_macro);
    [~, Ic]   = hhdoll.utils.hp_filter(log(I ./ P), opts.lambda_macro);
    [~, Crec] = hhdoll.utils.hp_filter(CreDoll,     opts.lambda_macro);
    [~, Dc]   = hhdoll.utils.hp_filter(DepoDoll,    opts.lambda_macro);
    [~, SPc]  = hhdoll.utils.hp_filter(log(S ./ P), opts.lambda_rer);

    stats.stdY       = std(Yc);
    stats.stdNX      = std(NXc);
    stats.stdI       = std(Ic);
    stats.sd_Depo    = std(Dc);
    stats.sd_Cre     = std(Crec);
    stats.sd_SP      = std(SPc);
    stats.corr       = hhdoll.utils.corr_vec(Yc, SPc);
    stats.stdC       = std(Cc);
    stats.corrYNX    = hhdoll.utils.corr_vec(Yc, NXc);
    stats.corrIY     = hhdoll.utils.corr_vec(Ic, Yc);
    stats.corrINX    = hhdoll.utils.corr_vec(Ic, NXc);
    stats.corrCS     = hhdoll.utils.corr_vec(Cc, SPc);
    stats.corrDepCre = hhdoll.utils.corr_vec(CreDoll, DepoDoll);
end
