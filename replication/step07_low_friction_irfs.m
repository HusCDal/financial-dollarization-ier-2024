function res = step07_low_friction_irfs(base_model, cfg)
% STEP07_LOW_FRICTION_IRFS Compare benchmark vs. low financial friction economy.
%
% Purpose:
%   Refactored replacement for `NoFinFric.m` and `PlotIrf.m`. Compares the
%   benchmark monitoring cost (`mu = 0.12`) against a low-friction economy
%   (`mu = 0.011`) in response to a +25bp foreign interest rate shock,
%   computes welfare change `DeltaU` and simulated correlations, and exports
%   `IrfNoFin.pdf`.
%
% Inputs:
%   base_model [struct] - Compiled model struct.
%   cfg        [struct] - Configuration struct from config_replication().
%
% Outputs:
%   res [struct] - Struct containing `.ss`, `.irf_raw`, `.DeltaU`,
%                  `.corrsy`, `.Deporat`, `.Crerat`, `.Spreads`, and IRF series.
%   Files written:
%     - output/figures/IrfNoFin.pdf

    p0 = base_model.params;
    id = base_model.idx.endo;
    nt = cfg.girf.horizon_std;
    tt = 1:nt;

    mugrid = [p0.mu, 0.011];
    rng(cfg.seeds.sim);
    shock_mat_sim = randn(2000, base_model.M_.exo_nbr);

    res = struct();
    res.tt = tt;
    res.ss = zeros(base_model.M_.endo_nbr, 2);

    for j = 1:2
        [m_j, info] = hhdoll.model.resolve(base_model, struct('mu', mugrid(j)));
        assert(info(1) == 0, 'step07: resolve failed for j=%d', j);

        ss = hhdoll.sim.stochastic_steady_state(m_j, cfg.burn.nofin);
        res.ss(:, j) = ss;

        ds  = ss(id.d);   fs   = ss(id.f);
        Lds = ss(id.L_d); Lfs  = ss(id.L_f);
        ths = ss(id.theta); Ns = ss(id.N);
        res.Spreads(j) = ss(id.Spread);
        res.Deporat(j) = fs / (ds + fs);
        res.bf(j)      = (Lfs - 1) * Ns * ths;
        res.bl(j)      = (Lds - 1) * Ns * (1 - ths);
        res.Crerat(j)  = res.bf(j) / (res.bf(j) + res.bl(j));

        girf_opts = struct( ...
            'seed', cfg.seeds.girf_nofin + j, ...
            'batch_size', cfg.girf.batch_size);
        IRF = hhdoll.sim.compute_girf(m_j, ss, 'e_Rf', 0.0025 / p0.sigma_Rf, ...
            nt, cfg.girf.draws_standard, girf_opts);
        res.irf_raw(:, :, j) = IRF;

        Y  = IRF(id.Y, :);     Yss  = ss(id.Y);
        C  = IRF(id.C, :);     Css  = ss(id.C);
        S  = IRF(id.S, :);     Sss  = ss(id.S);
        L  = IRF(id.lh, :);    Lss  = ss(id.lh);
        d  = IRF(id.d, :);     dss  = ss(id.d);
        f  = IRF(id.f, :);     fss  = ss(id.f);
        N  = IRF(id.N, :);     Nss  = ss(id.N);
        Q  = IRF(id.Q, :);     Qss  = ss(id.Q);
        Lf = IRF(id.L_f, :);   Lfss = ss(id.L_f);
        Ld = IRF(id.L_d, :);   Ldss = ss(id.L_d);
        th = IRF(id.theta, :); thss = ss(id.theta);
        NX = IRF(id.NX, :);
        Rf = IRF(id.Rf, :);
        I  = IRF(id.I, :);     Iss  = ss(id.I);

        res.Uss(j) = ss(id.U);
        bf_irf = (N + Nss) .* (th + thss) .* (Lfss + Lf - 1);
        bl_irf = (N + Nss) .* (1 - th - thss) .* (Ldss + Ld - 1);

        res.Rf               = Rf;
        res.Cirf(j, :)       = log(C + Css) - log(Css);
        res.Yirf(j, :)       = log(Y + Yss) - log(Yss);
        res.NXirf(j, :)      = NX ./ Yss;
        res.Iirf(j, :)       = log(I + Iss) - log(Iss);
        res.Sirf(j, :)       = log(S + Sss) - log(Sss);
        res.Nirf(j, :)       = log(N + Nss) - log(Nss);
        res.Qirf(j, :)       = log(Q + Qss) - log(Qss);
        res.Lirf(j, :)       = log(L + Lss) - log(Lss);
        res.Levirf(j, :)     = log((Lf + Lfss) .* (th + thss) + (Ld + Ldss) .* (1 - th - thss)) ...
                               - log(Lfss * thss + Ldss * (1 - thss));
        res.TotSav_irf(j, :) = log(f + d + fss + dss) - log(dss + fss);
        res.TotBor_irf(j, :) = log(bf_irf + bl_irf) - log(res.bf(j) + res.bl(j));

        % Simulation stats (preserves legacy NoFinFric.m lambda=1600 for both Y/P and S/P)
        yy1 = hhdoll.sim.simulate_pruned3(m_j, ss, shock_mat_sim);
        Ysim = yy1(id.Y, :);
        Csim = yy1(id.C, :);
        Ssim = yy1(id.S, :);
        Psim = yy1(id.P, :);
        Nsim = yy1(id.N, :);
        Isim = yy1(id.I, :);

        [~, Yc]  = hhdoll.utils.hp_filter(log(Ysim ./ Psim), 1600);
        [~, SPc] = hhdoll.utils.hp_filter(log(Ssim ./ Psim), 1600);

        res.corrsy(j)  = hhdoll.utils.corr_vec(Yc, SPc);
        res.Cs(j)      = Css;
        res.Csigma(j)  = std(Csim);
        res.Spsigma(j) = std(Ssim ./ Psim);
        res.Nsigma(j)  = std(Nsim ./ Psim);
        res.Isigma(j)  = std(Isim ./ Psim);
        res.Ks(j)      = ss(id.K);
        res.Ss(j)      = Sss;
        res.Ys(j)      = Yss;
        res.NXs(j)     = ss(id.NX);
        res.Ns(j)      = Nss;
    end

    Cd = res.Cs(1)^(-p0.gamma) / (1 - p0.beta);
    res.DeltaU = ((res.Uss(2) - res.Uss(1)) / Cd) / res.Cs(1);

    if cfg.save_figures
        hhdoll.plot.plot_irf_comparison(res, ...
            fullfile(cfg.paths.output_figures, 'IrfNoFin.pdf'), ...
            'Low Friction', false);
    end
end
