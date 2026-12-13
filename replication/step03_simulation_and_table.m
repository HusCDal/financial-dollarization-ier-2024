function res = step03_simulation_and_table(base_model, cfg)
% STEP03_SIMULATION_AND_TABLE Run 5000-period simulation, leverage table, and figures.
%
% Purpose:
%   Refactored replacement for `simul.m`. Simulates 5000 quarters around
%   the baseline stochastic steady state, computes leverage and default
%   moments, writes `Leverage_table.tex`, and generates the dollarization
%   and UIP-spread simulation plots.
%
% Inputs:
%   base_model [struct] - Compiled model struct.
%   cfg        [struct] - Configuration struct from config_replication().
%
% Outputs:
%   res [struct] - Struct containing `.ss`, `.Lds`, `.Lfs`, `.mDef_f`,
%                  `.mDef_l`, `.CorrSf`, `.CorrSl`, `.tt`, `.DepoDoll_tt`,
%                  `.CreDoll_tt`, `.DepoTr`, `.CreTr`, `.DepoSyn`,
%                  `.CreSyn`, `.STr_hp`, `.S_tt`, `.Spread_tt`, `.SpTr`.
%   Files written:
%     - output/tables/Leverage_table.tex (Table A1)
%     - output/figures/simi.pdf (Fig. 10), simiuip.pdf (Fig. 11)
%     - output/figures/simiSyn2.pdf, simiuipSyn2.pdf (Fig. A5)
%     - output/figures/simiTr.pdf, simiuipTr.pdf (Fig. A6)
%     - output/figures/simiSyn.pdf, simiuipSyn.pdf (Fig. A7)
%     - output/figures/STr.pdf (Fig. A8)
%     - (Optional if cfg.generate_legacy_variants==true: simiCyc.pdf)

    [model, info] = hhdoll.model.resolve(base_model);
    assert(info(1) == 0, 'step03: baseline resolve failed');

    ss = hhdoll.sim.stochastic_steady_state(model, cfg.burn.simul);
    rng(cfg.seeds.sim);
    shock_mat = randn(5000, model.M_.exo_nbr);
    yy1 = hhdoll.sim.simulate_pruned3(model, ss, shock_mat);

    id = model.idx.endo;
    f_s       = yy1(id.f, :);
    d_s       = yy1(id.d, :);
    Ld        = yy1(id.L_d, :);
    Lf        = yy1(id.L_f, :);
    th        = yy1(id.theta, :);
    Spread_s  = yy1(id.Spread, :);
    S_s       = yy1(id.S, :);
    Default_l = yy1(id.Default_l, :);
    Default_f = yy1(id.Default_f, :);

    Depr   = S_s(2:end) ./ S_s(1:end-1);
    mDef_f = mean(Default_f);
    mDef_l = mean(Default_l);
    CorrSf = hhdoll.utils.corr_vec(Depr, Default_f(2:end));
    CorrSl = hhdoll.utils.corr_vec(Depr, Default_l(2:end));
    Lds    = ss(id.L_d);
    Lfs    = ss(id.L_f);

    bf       = (Lf - 1) .* th;
    bL       = (Ld - 1) .* (1 - th);
    CreDoll  = bf ./ (bf + bL);
    DepoDoll = f_s ./ (f_s + d_s);

    tt = 2100:2300;
    [DepoTr, DepoCyc] = hhdoll.utils.hp_filter(DepoDoll(tt), 1600);
    [CreTr,  CreCyc]  = hhdoll.utils.hp_filter(CreDoll(tt), 1600);
    [STr_hp, ~]       = hhdoll.utils.hp_filter(S_s(tt), 1600);
    [SpTr,   ~]       = hhdoll.utils.hp_filter(Spread_s(tt) * 400, 1600);

    % Synthetic constant-exchange-rate series (legacy simul.m line 87 uses mean(S(tt)))
    S_mean  = mean(S_s(tt));
    fSyn    = f_s(tt) ./ S_s(tt) .* S_mean;
    bfSyn   = bf(tt)  ./ S_s(tt) .* S_mean;
    CreSyn  = bfSyn ./ (bfSyn + bL(tt));
    DepoSyn = fSyn  ./ (fSyn  + d_s(tt));

    % Write Leverage_table.tex
    % NOTE: Legacy simul.m lines 191-192 printed Lds (1.81) on the L_t^f row
    % and Lfs (1.70) on the L_t^d row. Preserved verbatim for exact published
    % replication fidelity.
    lev_lines = { ...
        '\begin{tabular}{cc}', ...
        ' & \tabularnewline', ...
        '\hline ', ...
        '\hline ', ...
        sprintf('Average Dollar Leverage $L_{t}^{f}$ &%4.2f \\tabularnewline', Lds), ...
        sprintf('Average Peso Leverage $L_{t}^{d}$ &%4.2f \\tabularnewline', Lfs), ...
        sprintf('Average Dollar Default Rate $100F\\left(\\bar{w}_{f,t}\\frac{S_{t}}{S_{t-1}}\\right)$ &%4.2f $\\%%$ \\tabularnewline', mDef_f * 100), ...
        sprintf('Average Peso Default Rate $100F\\left(\\bar{w}_{l,t}\\right)$ &%4.2f $\\%%$ \\tabularnewline', mDef_l * 100), ...
        sprintf('$corr\\left(\\frac{S_{t}}{S_{t-1}},F\\left(\\bar{w}_{f,t}\\frac{S_{t}}{S_{t-1}}\\right)\\right)$ &%4.2f \\tabularnewline', CorrSf), ...
        sprintf('$corr\\left(\\frac{S_{t}}{S_{t-1}},F\\left(\\bar{w}_{l,t}\\right)\\right)$ &%4.2f \\tabularnewline', CorrSl), ...
        '\hline ', ...
        '\hline ', ...
        '& \tabularnewline', ...
        '\end{tabular}'};
    hhdoll.utils.write_latex_table(fullfile(cfg.paths.output_tables, 'Leverage_table.tex'), lev_lines);

    if cfg.save_figures
        fig_dir = cfg.paths.output_figures;

        % Main-text Figures 10 & 11 (raw simulated series)
        plot_dual_axis(tt, CreDoll(tt), DepoDoll(tt), [1 0 0], [0 0 1], ...
            'Credit Dollarization', 'Deposit Dollarization', ...
            fullfile(fig_dir, 'simi.pdf'));

        plot_dual_axis(tt, Spread_s(tt) * 400, DepoDoll(tt), [0 1 0], [0 0 1], ...
            'Spread (APR)', 'Deposit Dollarization', ...
            fullfile(fig_dir, 'simiuip.pdf'));

        % Online Appendix Figure A5 (fixed exchange rate)
        plot_dual_axis(tt, CreSyn, DepoSyn, [1 0 0], [0 0 1], ...
            'Credit Dollarization', 'Deposit Dollarization', ...
            fullfile(fig_dir, 'simiSyn2.pdf'));

        plot_dual_axis(tt, Spread_s(tt) * 400, DepoSyn, [0 1 0], [0 0 1], ...
            'Spread (APR)', 'Deposit Dollarization', ...
            fullfile(fig_dir, 'simiuipSyn2.pdf'));

        % Online Appendix Figure A6 (HP-filtered trends)
        plot_dual_axis(tt, CreTr, DepoTr, [1 0 0], [0 0 1], ...
            'Credit Dollarization', 'Deposit Dollarization', ...
            fullfile(fig_dir, 'simiTr.pdf'));

        plot_dual_axis(tt, SpTr, DepoTr, [0 1 0], [0 0 1], ...
            'Spread (APR)', 'Deposit Dollarization', ...
            fullfile(fig_dir, 'simiuipTr.pdf'));

        % Online Appendix Figure A7 (trend exchange rate) & Figure A8 (STr)
        fSyn_hp    = f_s(tt) ./ S_s(tt) .* STr_hp;
        bfSyn_hp   = bf(tt)  ./ S_s(tt) .* STr_hp;
        CreSyn_hp  = bfSyn_hp ./ (bfSyn_hp + bL(tt));
        DepoSyn_hp = fSyn_hp  ./ (fSyn_hp  + d_s(tt));
        plot_dual_axis(tt, CreSyn_hp, DepoSyn_hp, [1 0 0], [0 0 1], ...
            'Credit Dollarization', 'Deposit Dollarization', ...
            fullfile(fig_dir, 'simiSyn.pdf'));

        plot_dual_axis(tt, Spread_s(tt) * 400, DepoSyn_hp, [0 1 0], [0 0 1], ...
            'Spread (APR)', 'Deposit Dollarization', ...
            fullfile(fig_dir, 'simiuipSyn.pdf'));

        f_str = figure('Visible', 'off');
        plot(tt, STr_hp, tt, S_s(tt));
        ax = gca;
        ax.ColorOrder = [0, 0.5, 0.75; 0.85, 0.325, 0.098];
        title('Model Simulation', 'FontSize', 9);
        hhdoll.plot.save_pdf(f_str, fullfile(fig_dir, 'STr.pdf'), 1.5, 'standard');
        close(f_str);

        % Optional exploratory cyclical-component variant
        if cfg.generate_legacy_variants
            plot_dual_axis(tt, CreCyc, DepoCyc, [1 0 0], [0 0 1], ...
                'Credit Dollarization', 'Deposit Dollarization', ...
                fullfile(fig_dir, 'simiCyc.pdf'));
        end
    end

    res = struct( ...
        'ss', ss, 'Lds', Lds, 'Lfs', Lfs, 'mDef_f', mDef_f, 'mDef_l', mDef_l, ...
        'CorrSf', CorrSf, 'CorrSl', CorrSl, 'tt', tt, ...
        'DepoDoll_tt', DepoDoll(tt), 'CreDoll_tt', CreDoll(tt), ...
        'DepoTr', DepoTr, 'CreTr', CreTr, 'DepoCyc', DepoCyc, 'CreCyc', CreCyc, ...
        'DepoSyn', DepoSyn, 'CreSyn', CreSyn, 'STr_hp', STr_hp, ...
        'S_tt', S_s(tt), 'Spread_tt', Spread_s(tt), 'SpTr', SpTr);
end

function plot_dual_axis(tt, y_left, y_right, col_left, col_right, lbl_left, lbl_right, out_pdf)
    fig = figure('Visible', 'off');
    set(fig, 'defaultAxesColorOrder', [col_left; col_right]);
    yyaxis right;
    plot(tt, y_right);
    ylabel(lbl_right, 'FontSize', 9);
    yyaxis left;
    plot(tt, y_left);
    ylabel(lbl_left, 'FontSize', 9);
    title('Model Simulation', 'FontSize', 9);
    xlabel('t');
    hhdoll.plot.save_pdf(fig, out_pdf, 1.5, 'standard');
    close(fig);
end
