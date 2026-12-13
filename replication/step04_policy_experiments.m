function res = step04_policy_experiments(base_model, lev_grid, cfg)
% STEP04_POLICY_EXPERIMENTS Run de-dollarization policy counterfactuals & IRFs.
%
% Purpose:
%   Refactored replacement for `GetIRFDollar.m`, `PrintTable.m`, and
%   `PlotIrf.m`. Evaluates the de-dollarization policy (`fbar=0`,
%   `dbar=dbar+fbar`) under both Benchmark leverage (`k=1`) and High
%   leverage (`k=2`, index 15 of `lev_grid`), computes +25bp foreign-rate
%   GIRFs and 2000-period simulated volatility/welfare changes, writes all
%   4 policy LaTeX tables, and exports both IRF comparison PDFs.
%
% Inputs:
%   base_model [struct] - Compiled model struct.
%   lev_grid   [struct] - Leverage grid struct from step02_leverage_grid().
%   cfg        [struct] - Configuration struct from config_replication().
%
% Outputs:
%   res [1x2 struct] - Results for k=1 (Benchmark) and k=2 (High Leverage),
%                      containing steady-state moments, volatility stats,
%                      welfare change `.DeltaU`, and IRF series.
%   Files written:
%     - output/tables/Table_Policy.tex, Table_PolicyChange.tex
%     - output/tables/Table_Policy_HighLev.tex, Table_PolicyChange_HighLev.tex
%     - output/figures/IrfDollar.pdf, IrfDollarHighLev.pdf

    p0 = base_model.params;
    id = base_model.idx.endo;
    nt = cfg.girf.horizon_std;
    tt = 1:nt;

    pol_tables       = {'Table_Policy.tex', 'Table_Policy_HighLev.tex'};
    pol_change_files = {'Table_PolicyChange.tex', 'Table_PolicyChange_HighLev.tex'};
    fig_files        = {'IrfDollar.pdf', 'IrfDollarHighLev.pdf'};

    rng(cfg.seeds.sim);
    shock_mat_sim = randn(2000, base_model.M_.exo_nbr);

    res = repmat(struct(), 1, 2);

    for k = 1:2
        if k == 1
            gamma_e_k = p0.gamma_e;
            fb_k      = p0.fbar;
            db_k      = p0.dbar;
        else
            gamma_e_k = lev_grid.gammagrid(15);
            fb_k      = lev_grid.fbargrid(15);
            db_k      = lev_grid.dbargrid(15);
        end

        r = struct();
        r.ss = zeros(base_model.M_.endo_nbr, 2);
        m_cur = base_model;

        for j = 1:2
            if j == 1
                upd = struct('eps2', 0, 'gamma_e', gamma_e_k, 'fbar', fb_k, 'dbar', db_k);
            else
                upd = struct('eps2', 0, 'gamma_e', gamma_e_k, 'fbar', 0, 'dbar', db_k + fb_k);
            end

            % Warm-start j=2 from j=1 steady state (matching legacy GetIRFDollar.m)
            [m_j, info] = hhdoll.model.resolve(m_cur, upd);
            assert(info(1) == 0, 'step04: resolve failed for k=%d, j=%d', k, j);
            m_cur = m_j;

            ss = hhdoll.sim.stochastic_steady_state(m_j, cfg.burn.policy);
            r.ss(:, j) = ss;

            % Fast batched GIRF to +25bp foreign interest rate shock
            girf_opts = struct( ...
                'seed', cfg.seeds.girf_policy + 10 * k + j, ...
                'batch_size', cfg.girf.batch_size);
            IRF = hhdoll.sim.compute_girf(m_j, ss, 'e_Rf', 0.0025 / p0.sigma_Rf, ...
                nt, cfg.girf.draws_standard, girf_opts);

            r.irf_raw(:, :, j) = IRF;

            Y   = IRF(id.Y, :);     Yss   = ss(id.Y);
            C   = IRF(id.C, :);     Css   = ss(id.C);
            S   = IRF(id.S, :);     Sss   = ss(id.S);
            L   = IRF(id.lh, :);    Lss   = ss(id.lh);
            N   = IRF(id.N, :);     Nss   = ss(id.N);
            Q   = IRF(id.Q, :);     Qss   = ss(id.Q);
            d   = IRF(id.d, :);     dss   = ss(id.d);
            f   = IRF(id.f, :);     fss   = ss(id.f);
            Lf  = IRF(id.L_f, :);   Lfss  = ss(id.L_f);
            Ld  = IRF(id.L_d, :);   Ldss  = ss(id.L_d);
            th  = IRF(id.theta, :); thss  = ss(id.theta);
            NX  = IRF(id.NX, :);
            Rf  = IRF(id.Rf, :);
            I   = IRF(id.I, :);     Iss   = ss(id.I);

            r.Uss(j) = ss(id.U);
            r.bf(j)  = (Lfss - 1) * Nss * thss;
            r.bl(j)  = (Ldss - 1) * Nss * (1 - thss);
            bf_irf   = (N + Nss) .* (th + thss) .* (Lfss + Lf - 1);
            bl_irf   = (N + Nss) .* (1 - th - thss) .* (Ldss + Ld - 1);

            r.Rf              = Rf;
            r.Cirf(j, :)      = log(C + Css) - log(Css);
            r.Yirf(j, :)      = log(Y + Yss) - log(Yss);
            r.NXirf(j, :)     = NX ./ Yss;
            r.Iirf(j, :)      = log(I + Iss) - log(Iss);
            r.Sirf(j, :)      = log(S + Sss) - log(Sss);
            r.Nirf(j, :)      = log(N + Nss) - log(Nss);
            r.Qirf(j, :)      = log(Q + Qss) - log(Qss);
            r.Lirf(j, :)      = log(L + Lss) - log(Lss);
            r.Levirf(j, :)    = log((Lf + Lfss) .* (th + thss) + (Ld + Ldss) .* (1 - th - thss)) ...
                                - log(Lfss * thss + Ldss * (1 - thss));
            r.TotSav_irf(j, :) = log(f + d + fss + dss) - log(dss + fss);
            r.TotBor_irf(j, :) = log(bf_irf + bl_irf) - log(r.bf(j) + r.bl(j));

            % 2000-period simulation for volatility and correlation statistics
            yy1 = hhdoll.sim.simulate_pruned3(m_j, ss, shock_mat_sim);
            Ysim = yy1(id.Y, :);
            Csim = yy1(id.C, :);
            Ssim = yy1(id.S, :);
            Psim = yy1(id.P, :);
            Nsim = yy1(id.N, :);
            Isim = yy1(id.I, :);

            [~, Yc]  = hhdoll.utils.hp_filter(log(Ysim ./ Psim), 1600);
            [~, SPc] = hhdoll.utils.hp_filter(log(Ssim ./ Psim), 16);

            r.corrsy(j)  = hhdoll.utils.corr_vec(Yc, SPc);
            r.Cs(j)      = Css;
            r.Csigma(j)  = std(Csim);
            r.Spsigma(j) = std(Ssim ./ Psim);
            r.Nsigma(j)  = std(Nsim ./ Psim);
            r.Isigma(j)  = std(Isim ./ Psim);
            r.Ks(j)      = ss(id.K);
            r.Ss(j)      = Sss;
            r.Ys(j)      = Yss;
            r.NXs(j)     = ss(id.NX);
            r.Ns(j)      = Nss;
            r.Rs(j)      = ss(id.R);
            r.Spreads(j) = ss(id.Spread);
            r.thetas(j)  = thss;
            r.Crerat(j)  = r.bf(j) / (r.bf(j) + r.bl(j));
            r.ds(j)      = dss;
            r.fs(j)      = fss;
            r.Deporat(j) = fss / (dss + fss);
            r.Borrat(j)  = r.bf(j) / fss;
        end

        Cd = r.Cs(1)^(-p0.gamma) / (1 - p0.beta);
        r.DeltaU = ((r.Uss(2) - r.Uss(1)) / Cd) / r.Cs(1);
        r.tt = tt;

        write_policy_tables(r, ...
            fullfile(cfg.paths.output_tables, pol_tables{k}), ...
            fullfile(cfg.paths.output_tables, pol_change_files{k}));

        if cfg.save_figures
            hhdoll.plot.plot_irf_comparison(r, ...
                fullfile(cfg.paths.output_figures, fig_files{k}), ...
                'No Dollarization', false);
        end

        if k == 1
            res = r;
        else
            res(2) = r;
        end
    end
end

function write_policy_tables(r, pol_file, change_file)
    pol_lines = { ...
        '\begin{center}', ...
        '\begin{tabular}{ccc}', ...
        'Variable & Benchmark & Policy\tabularnewline', ...
        '\hline ', ...
        '\hline ', ...
        sprintf('Deposit Dollarization $\\left(\\frac{f}{f+d}\\right)$ & %4.2f &%4.2f \\tabularnewline', r.Deporat(1), r.Deporat(2)), ...
        sprintf('Credit Dollarization$\\left(\\frac{b_{f}}{b_{f}+b_{l}}\\right)$ & %4.2f &%4.2f \\tabularnewline', r.Crerat(1), r.Crerat(2)), ...
        sprintf('External Borrowing Ratio$\\left(\\frac{b_{f}}{f}\\right)$ & %4.2f & %4.2f \\tabularnewline', r.Borrat(1), r.Borrat(2)), ...
        sprintf('Trade Balance $\\left(100*\\frac{NX}{Y}\\right)$ & %4.2f & %4.2f \\tabularnewline', r.NXs(1) / r.Ys(1) * 100, r.NXs(2) / r.Ys(2) * 100), ...
        sprintf('$\\rho\\left(\\frac{Y_{t}}{P_{t}},\\frac{S_{t}}{P_{t}}\\right)$ & %4.2f & %4.2f \\tabularnewline', r.corrsy(1), r.corrsy(2)), ...
        '\hline ', ...
        '\hline ', ...
        ' &  & \tabularnewline', ...
        '\end{tabular}', ...
        '\par\end{center}'};
    hhdoll.utils.write_latex_table(pol_file, pol_lines);

    chg_lines = { ...
        '\begin{center}', ...
        '\begin{tabular}{cc}', ...
        'Variable & $\Delta$ Change\tabularnewline', ...
        '\hline ', ...
        '\hline ', ...
        sprintf('Consumption $(C)$ &%4.2f \\%%  \\tabularnewline', 100 * (r.Cs(2) - r.Cs(1)) / r.Cs(1)), ...
        sprintf('Consumption Volatility $(\\sigma (C))$ &%4.2f \\%%  \\tabularnewline', 100 * (r.Csigma(2) - r.Csigma(1)) / r.Csigma(1)), ...
        sprintf('Investment Volatility $(\\sigma (I))$ &%4.2f \\%%  \\tabularnewline', 100 * (r.Isigma(2) - r.Isigma(1)) / r.Isigma(1)), ...
        sprintf('Exchange Rate Volatility $(\\sigma (S/P))$ &%4.2f \\%%  \\tabularnewline', 100 * (r.Spsigma(2) - r.Spsigma(1)) / r.Spsigma(1)), ...
        sprintf('Exchange Rate$(S)$ &%4.2f \\%%  \\tabularnewline', 100 * (r.Ss(2) - r.Ss(1)) / r.Ss(1)), ...
        sprintf('Local interest rate $(R)$ & %4.2f  (\\%% APR) \\tabularnewline', (r.Rs(2) - r.Rs(1)) * 400), ...
        sprintf('Spread $\\left(R-\\mathbb{E} \\Delta SR_{f}\\right)$ &%4.4f  (\\%% APR) \\tabularnewline', (r.Spreads(2) - r.Spreads(1)) * 400), ...
        sprintf('Total Savings $(d+f)$ &%4.2f\\%%  \\tabularnewline', 100 * (r.ds(2) + r.fs(2) - r.ds(1) - r.fs(1)) / (r.ds(1) + r.fs(1))), ...
        sprintf('Capital $(K)$ & %4.2f\\%% \\tabularnewline', 100 * (r.Ks(2) - r.Ks(1)) / r.Ks(1)), ...
        sprintf('Net Worth $(N)$ &%4.2f\\%%  \\tabularnewline', 100 * (r.Ns(2) - r.Ns(1)) / r.Ns(1)), ...
        sprintf('Net Worth Volatility $(\\sigma (N))$ &%4.2f \\%%  \\tabularnewline', 100 * (r.Nsigma(2) - r.Nsigma(1)) / r.Nsigma(1)), ...
        sprintf('Welfare $(\\Delta U)$ & %4.2f\\%%  \\tabularnewline', r.DeltaU * 100), ...
        '\hline ', ...
        '\hline ', ...
        ' & \tabularnewline', ...
        '\end{tabular}', ...
        '\par\end{center}'};
    hhdoll.utils.write_latex_table(change_file, chg_lines);
end
