function res = step09_comparative_statics(base_model, lev_grid, cfg)
% STEP09_COMPARATIVE_STATICS Generate monitoring-cost and welfare comparative statics.
%
% Purpose:
%   Refactored replacement for `MuGrid.m` and `gammagridU.m`.
%   Part A sweeps financial friction `mu` across 40 points to generate
%   `CreditMu.pdf`, `DepostiMu.pdf`, and `SpreadMu.pdf`.
%   Part B sweeps leverage/survival `gamma_e` (k=1), adjustment cost `psi`
%   (k=2), and export elasticity `varphi` (k=3) to compute de-dollarization
%   welfare changes `DeltaU` and generate `gammaDeltaU.pdf`, `psiDeltaU.pdf`,
%   and `varphiDeltaU.pdf` (removing the legacy `k=3;` override that skipped
%   k=1 and k=2).
%
% Inputs:
%   base_model [struct] - Compiled model struct.
%   lev_grid   [struct] - Leverage grid struct from step02_leverage_grid().
%   cfg        [struct] - Configuration struct from config_replication().
%
% Outputs:
%   res [struct] - Struct with fields `.mu_grid` and `.gamma_grid` (1x3 struct).
%   Files written:
%     - output/figures/CreditMu.pdf, DepostiMu.pdf, SpreadMu.pdf
%     - output/figures/gammaDeltaU.pdf, psiDeltaU.pdf, varphiDeltaU.pdf

    p0 = base_model.params;
    id = base_model.idx.endo;
    fig_dir = cfg.paths.output_figures;

    % ---------------------------------------------------------------------
    % Part A: Monitoring cost (mu) grid (MuGrid.m)
    % ---------------------------------------------------------------------
    mugrid = linspace(0.022, 0.9, 40);
    nn_mu = numel(mugrid);
    Crerat_mu  = zeros(1, nn_mu);
    Deporat_mu = zeros(1, nn_mu);
    Spreads_mu = zeros(1, nn_mu);

    m_mu = base_model;
    for i = 1:nn_mu
        % Warm-start sequentially along mu grid (matching legacy MuGrid.m)
        [m_i, info] = hhdoll.model.resolve(m_mu, struct('mu', mugrid(i)));
        assert(info(1) == 0, 'step09 (MuGrid): resolve failed at i=%d', i);
        m_mu = m_i;

        ss = hhdoll.sim.stochastic_steady_state(m_i, cfg.burn.grids);
        ds = ss(id.d);   fs  = ss(id.f);
        Lds = ss(id.L_d); Lfs = ss(id.L_f);
        th  = ss(id.theta); Ns = ss(id.N);
        bf = (Lfs - 1) * Ns * th;
        bl = (Lds - 1) * Ns * (1 - th);

        Spreads_mu(i) = ss(id.Spread);
        Deporat_mu(i) = fs / (ds + fs);
        Crerat_mu(i)  = bf / (bf + bl);
    end

    if cfg.save_figures
        f1 = figure('Visible', 'off');
        plot(mugrid, Crerat_mu * 100);
        ylabel('Credit Dollarization ($\%$)');
        xlabel('$\mu$');
        hhdoll.plot.save_pdf(f1, fullfile(fig_dir, 'CreditMu.pdf'), 1.1, 'standard');
        close(f1);

        % Filename 'DepostiMu.pdf' preserved verbatim for LaTeX compatibility
        f2 = figure('Visible', 'off');
        plot(mugrid, Deporat_mu * 100);
        ylabel('Deposit Dollarization ($\%$)');
        hhdoll.plot.save_pdf(f2, fullfile(fig_dir, 'DepostiMu.pdf'), 1.1, 'standard');
        close(f2);

        f3 = figure('Visible', 'off');
        plot(mugrid, Spreads_mu * 400);
        xlabel('$\mu$');
        ylabel('Spread (APR )');
        hhdoll.plot.save_pdf(f3, fullfile(fig_dir, 'SpreadMu.pdf'), 1.1, 'standard');
        close(f3);
    end

    % ---------------------------------------------------------------------
    % Part B: Welfare change of de-dollarization across gamma_e, psi, varphi
    % ---------------------------------------------------------------------
    nn_g = 15;
    psigrid    = linspace(0.5, 5, nn_g);
    varphigrid = linspace(1, 3, nn_g);
    grids      = {lev_grid.gammagrid, psigrid, varphigrid};

    gamma_grid = repmat(struct('grid', [], 'DeltaU', [], 'Lev', []), 1, 3);

    for k = 1:3
        DeltaU = zeros(1, nn_g);
        Lev    = zeros(1, nn_g);
        m_cur  = base_model;

        for j = 1:nn_g
            upd_base = struct('eps2', 0, 'gamma_e', p0.gamma_e, 'psi', p0.psi, 'varphi', 1.0);
            fb = p0.fbar;
            db = p0.dbar;

            if k == 1
                upd_base.gamma_e = lev_grid.gammagrid(j);
                fb = lev_grid.fbargrid(j);
                db = lev_grid.dbargrid(j);
            elseif k == 2
                upd_base.psi = psigrid(j);
            else
                upd_base.varphi = varphigrid(j);
            end

            % Benchmark economy (sequential warm-start matching legacy gammagridU.m)
            upd1 = upd_base;
            upd1.fbar = fb;
            upd1.dbar = db;
            [m1, info1] = hhdoll.model.resolve(m_cur, upd1);
            assert(info1(1) == 0, 'step09 (gammagridU): benchmark resolve failed k=%d, j=%d', k, j);
            ss1 = hhdoll.sim.stochastic_steady_state(m1, cfg.burn.grids);

            Ubar = ss1(id.U);
            Cbar = ss1(id.C);
            Ld   = ss1(id.L_d);
            Lf   = ss1(id.L_f);
            th   = ss1(id.theta);
            Lev(j) = Ld * (1 - th) + Lf * th;

            % No-Dollarization policy economy
            upd2 = upd_base;
            upd2.fbar = 0;
            upd2.dbar = db + fb;
            [m2, info2] = hhdoll.model.resolve(m1, upd2);
            assert(info2(1) == 0, 'step09 (gammagridU): policy resolve failed k=%d, j=%d', k, j);
            m_cur = m2;
            ss2 = hhdoll.sim.stochastic_steady_state(m2, cfg.burn.grids);
            Uss = ss2(id.U);

            Cd = Cbar^(-p0.gamma) / (1 - p0.beta);
            DeltaU(j) = ((Uss - Ubar) / Cd) / Cbar;
        end

        gamma_grid(k).grid   = grids{k};
        gamma_grid(k).DeltaU = DeltaU;
        gamma_grid(k).Lev    = Lev;

        if cfg.save_figures
            fig = figure('Visible', 'off');
            if k == 1
                subplot(1, 2, 1);
                plot(lev_grid.gammagrid, DeltaU, '-');
                xlabel('$\gamma$', 'FontSize', 12);
                ylabel('$\Delta U$', 'FontSize', 12);
                subplot(1, 2, 2);
                plot(Lev, DeltaU, '-');
                xlabel('Leverage', 'FontSize', 12);
                ylabel('$\Delta U$', 'FontSize', 12);
                hhdoll.plot.save_pdf(fig, fullfile(fig_dir, 'gammaDeltaU.pdf'), 1.5, 'standard');
            elseif k == 2
                plot(psigrid, DeltaU, '-');
                xlabel('$\psi$', 'FontSize', 12);
                ylabel('$\Delta U$', 'FontSize', 12);
                hhdoll.plot.save_pdf(fig, fullfile(fig_dir, 'psiDeltaU.pdf'), 1.5, 'standard');
            else
                plot(varphigrid, DeltaU, '-');
                xlabel('$\varphi$', 'FontSize', 12);
                ylabel('$\Delta U$', 'FontSize', 12);
                hhdoll.plot.save_pdf(fig, fullfile(fig_dir, 'varphiDeltaU.pdf'), 1.5, 'standard');
            end
            close(fig);
        end
    end

    res = struct();
    res.mu_grid = struct( ...
        'mugrid',  mugrid, ...
        'Crerat',  Crerat_mu, ...
        'Deporat', Deporat_mu, ...
        'Spreads', Spreads_mu);
    res.gamma_grid = gamma_grid;
end
