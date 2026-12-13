function fig = plot_irf_comparison(series, out_pdf, legend_alt, is_sigma_shock)
% PLOT_IRF_COMPARISON Generate the 3x3 comparative IRF panel figure.
%
% Purpose:
%   Clean functional replacement for legacy script `PlotIrf.m` (zero
%   workspace variable leakage). Plots Benchmark (solid) vs. alternative
%   regime (dashed) across 9 macroeconomic and balance-sheet panels and
%   exports to PDF.
%
% Inputs:
%   series         [struct]      - Struct containing `.tt`, `.Sirf`, `.Nirf`,
%                                  `.Iirf`, `.Yirf`, `.Cirf`, `.TotSav_irf`,
%                                  `.Levirf`, `.TotBor_irf`, and either
%                                  (`.SigR`, `.sigma_Rf`) when `is_sigma_shock`
%                                  is true or `.Rf` otherwise.
%   out_pdf        [char|string] - Output PDF filepath (empty to skip saving).
%   legend_alt     [char|string] - Legend label for regime 2 (e.g., 'No Dollarization').
%   is_sigma_shock [logical]     - True for volatility shock (GetIRF), false for Rf shock.
%
% Outputs:
%   fig [Figure] - MATLAB figure handle (closed after saving if `out_pdf` provided).

    if nargin < 4 || isempty(is_sigma_shock)
        is_sigma_shock = false;
    end

    tt = series.tt;
    fig = figure('Visible', 'off');

    subplot(3, 3, 1);
    if is_sigma_shock
        plot(tt, exp(series.SigR) * series.sigma_Rf, tt, exp(series.SigR) * series.sigma_Rf);
        legend('Benchmark', char(legend_alt));
        title('$\sigma_R$');
    else
        plot(tt, series.Rf * 400, tt, series.Rf * 400, '--');
        legend('Benchmark', char(legend_alt));
        title('Rf');
        axis tight;
        ylabel('$\Delta \% (APR)$');
    end

    panels = { ...
        'Sirf',       'S',               100; ...
        'Nirf',       'Net Worth',       100; ...
        'Iirf',       'I',               100; ...
        'Yirf',       'Y',               100; ...
        'Cirf',       'C',               100; ...
        'TotSav_irf', 'Total Savings',   100; ...
        'Levirf',     'Leverage',        100; ...
        'TotBor_irf', 'Total Borrowing', 100};

    for p = 1:size(panels, 1)
        subplot(3, 3, p + 1);
        vals = series.(panels{p, 1}) * panels{p, 3};
        plot(tt, vals(1, :), tt, vals(2, :), '--');
        title(panels{p, 2});
        axis tight;
        ylabel('$\Delta \%$');
    end

    if ~isempty(out_pdf)
        hhdoll.plot.save_pdf(fig, out_pdf, 1.5, 'standard');
        close(fig);
    end
end
