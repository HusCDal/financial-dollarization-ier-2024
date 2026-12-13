function res = step08_cross_country_scatter(base_model, cfg)
% STEP08_CROSS_COUNTRY_SCATTER Generate cross-country comparative statics scatter plots.
%
% Purpose:
%   Refactored replacement for `CorScatter.m` and `scattererror.m`. Simulates
%   150 economies with dispersed shock volatilities using the frozen `xx2`
%   dispersion scales from `data/calibrated_params.json`, fits OLS trend
%   lines, and exports `CorrDepo.pdf`, `CreDepo.pdf`, and `SpreadDepo.pdf`.
%
% Inputs:
%   base_model [struct] - Compiled model struct.
%   cfg        [struct] - Configuration struct from config_replication().
%
% Outputs:
%   res [struct] - Struct with `.xx`, `.er`, `.Deporat`, `.corrSY`,
%                  `.corrSC`, `.Crerat`, `.Spreads`.
%   Files written:
%     - output/figures/CorrDepo.pdf, CreDepo.pdf, SpreadDepo.pdf
%     - (Optional if cfg.generate_legacy_variants==true: CorSpread.pdf)

    cal_data = jsondecode(fileread(cfg.paths.calib_json));
    xx = cal_data.scatter_scales(:)';

    scat_opts = struct( ...
        'burn',       cfg.burn.scatter, ...
        'T_sim',      5000, ...
        'seed_cross', cfg.seeds.scatter, ...
        'seed_sim',   cfg.seeds.sim, ...
        'lambda_hp',  16);

    [er, out] = hhdoll.calib.eval_scatter_moments(xx, base_model, 150, scat_opts);

    if cfg.save_figures
        fig_dir = cfg.paths.output_figures;
        xFit = linspace(min(out.Deporat) * 1.01, max(out.Deporat) * 0.95, 20);

        plot_scatter_fit(out.Deporat, out.corrSY, xFit, 1, ...
            'Deposit Dollarization', 'Corr(S/P,Y/P)', ...
            fullfile(fig_dir, 'CorrDepo.pdf'));

        plot_scatter_fit(out.Deporat, out.Crerat, xFit, 1, ...
            'Deposit Dollarization', 'Credit Dollarization', ...
            fullfile(fig_dir, 'CreDepo.pdf'));

        plot_scatter_fit(out.Deporat, out.Spreads, xFit, 400, ...
            'Deposit Dollarization', 'Spread (APR$\%$)', ...
            fullfile(fig_dir, 'SpreadDepo.pdf'));

        if cfg.generate_legacy_variants
            xFitSC = linspace(min(out.corrSC) * 1.01, max(out.corrSC) * 0.95, 20);
            plot_scatter_fit(out.corrSC, out.Spreads, xFitSC, 400, ...
                'Corr (S/p,C)', 'Spread (APR$\%$)', ...
                fullfile(fig_dir, 'CorSpread.pdf'));
        end
    end

    res = out;
    res.xx = xx;
    res.er = er;
end

function plot_scatter_fit(x, y, xFit, y_scale, xlbl, ylbl, out_pdf)
    fig = figure('Visible', 'off');
    hold on;
    plot(x, y * y_scale, 'k.');
    coeffs = polyfit(x, y, 1);
    yFit = polyval(coeffs, xFit) * y_scale;
    plot(xFit, yFit, 'b--', 'LineWidth', 1);
    xlabel(xlbl, 'FontSize', 12);
    ylabel(ylbl, 'FontSize', 12);
    hhdoll.plot.save_pdf(fig, out_pdf, 1.5, 'standard');
    close(fig);
end
