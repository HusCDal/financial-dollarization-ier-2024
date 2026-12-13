function res = step06_volatility_shock_irfs(base_model, cfg)
% STEP06_VOLATILITY_SHOCK_IRFS Compute GIRFs to foreign interest rate volatility shock.
%
% Purpose:
%   Refactored replacement for `GetIRF.m`, `PlotIrf.m`, and `plotIRFSigma.m`.
%   Computes 30-quarter Generalized IRFs to a 2-s.d. foreign interest rate
%   volatility shock (`e_sigR = 2`) under Benchmark and No-Dollarization
%   regimes using `cfg.girf.draws_vol` (default: 45,000) batched vectorized
%   Monte Carlo draws, exporting `IRFSigmaDollar.pdf` and `IRFSigma.pdf`.
%
% Inputs:
%   base_model [struct] - Compiled model struct.
%   cfg        [struct] - Configuration struct from config_replication().
%
% Outputs:
%   res [struct] - Struct containing `.ss`, `.irf_raw`, `.tt`, `.SigR`,
%                  `.sigma_Rf`, `.Spread_irf`, `.Crerat`, `.DollarSav`,
%                  `.PesoSav`, `.Sirf`, `.Nirf`, `.Iirf`, `.Yirf`, `.Cirf`,
%                  `.NXirf`, `.Levirf`, `.TotSav_irf`, `.TotBor_irf`.
%   Files written:
%     - output/figures/IRFSigmaDollar.pdf
%     - output/figures/IRFSigma.pdf

    p0 = base_model.params;
    id = base_model.idx.endo;
    nt = cfg.girf.horizon_vol;
    tt = 1:nt;

    res = struct();
    res.tt       = tt;
    res.sigma_Rf = p0.sigma_Rf;
    res.ss       = zeros(base_model.M_.endo_nbr, 2);

    for j = 1:2
        if j == 1
            upd = struct();
        else
            upd = struct('fbar', 0, 'dbar', p0.fbar + p0.dbar);
        end
        [m_j, info] = hhdoll.model.resolve(base_model, upd);
        assert(info(1) == 0, 'step06: resolve failed for j=%d', j);

        % Preserves legacy GetIRF.m burn=200 for exact numerical equivalence
        ss = hhdoll.sim.stochastic_steady_state(m_j, cfg.burn.vol);
        res.ss(:, j) = ss;

        girf_opts = struct( ...
            'seed', cfg.seeds.girf_vol + j, ...
            'batch_size', cfg.girf.batch_size);
        IRF = hhdoll.sim.compute_girf(m_j, ss, 'e_sigR', 2.0, ...
            nt, cfg.girf.draws_vol, girf_opts);
        res.irf_raw(:, :, j) = IRF;

        Y      = IRF(id.Y, :);      Yss      = ss(id.Y);
        C      = IRF(id.C, :);      Css      = ss(id.C);
        d      = IRF(id.d, :);      dss      = ss(id.d);
        f      = IRF(id.f, :);      fss      = ss(id.f);
        S      = IRF(id.S, :);      Sss      = ss(id.S);
        Spread = IRF(id.Spread, :);
        Q      = IRF(id.Q, :);      Qss      = ss(id.Q);
        NX     = IRF(id.NX, :);
        N      = IRF(id.N, :);      Nss      = ss(id.N);
        SigR   = IRF(id.sigR, :);
        I      = IRF(id.I, :);      Iss      = ss(id.I);
        Lf     = IRF(id.L_f, :);    Lfss     = ss(id.L_f);
        Ld     = IRF(id.L_d, :);    Ldss     = ss(id.L_d);
        th     = IRF(id.theta, :);  thss     = ss(id.theta);

        bfs    = (Lfss - 1) * thss * Nss;
        bls    = (Ldss - 1) * (1 - thss) * Nss;
        bf_irf = (N + Nss) .* (th + thss) .* (Lfss + Lf - 1);
        bl_irf = (N + Nss) .* (1 - th - thss) .* (Ldss + Ld - 1);

        res.SigR              = SigR;
        res.Spread_irf(j, :)  = Spread * 400;
        res.Crerat(j, :)      = bf_irf ./ (bf_irf + bl_irf);
        res.Dollarirf(j, :)   = (f + fss) ./ (f + fss + d + dss) - fss / (fss + dss);
        res.DollarSav(j, :)   = log(f + fss) - log(fss);
        res.PesoSav(j, :)     = log(d + dss) - log(dss);
        res.Savirf(j, :)      = log(f + fss + d + dss) - log(fss + dss);
        res.Cirf(j, :)        = log(C + Css) - log(Css);
        res.Yirf(j, :)        = log(Y + Yss) - log(Yss);
        res.NXirf(j, :)       = NX ./ Yss;
        res.Iirf(j, :)        = log(I + Iss) - log(Iss);
        res.Sirf(j, :)        = log(S + Sss) - log(Sss);
        res.Nirf(j, :)        = log(N + Nss) - log(Nss);
        res.Qirf(j, :)        = log(Q + Qss) - log(Qss);
        res.Levirf(j, :)      = log((Lf + Lfss) .* (th + thss) + (Ld + Ldss) .* (1 - th - thss)) ...
                                - log(Lfss * thss + Ldss * (1 - thss));
        res.TotSav_irf(j, :)  = log(f + d + fss + dss) - log(dss + fss);
        res.TotBor_irf(j, :)  = log(bf_irf + bl_irf) - log(bfs + bls);
    end

    if cfg.save_figures
        hhdoll.plot.plot_irf_comparison(res, ...
            fullfile(cfg.paths.output_figures, 'IRFSigmaDollar.pdf'), ...
            'No Dollarization', true);
        hhdoll.plot.plot_irf_sigma(res, ...
            fullfile(cfg.paths.output_figures, 'IRFSigma.pdf'));
    end
end
