function fig = plot_irf_paper(series, shock_type, out_pdf)
% PLOT_IRF_PAPER Generate the 5x3 full-variable IRF panel figure for the paper.
%
% Purpose:
%   Clean functional replacement for legacy script `PlotIrfPaper.m`. Plots
%   15 macroeconomic, financial, and dollarization impulse responses comparing
%   Benchmark vs. No Dollarization in portrait A4 layout.
%
% Inputs:
%   series     [struct]      - Struct containing `.tt`, `.Rf`, `.zirf`, `.xirf`,
%                              `.Cirf`, `.Yirf`, `.NXirf`, `.Iirf`, `.Sirf`,
%                              `.Nirf`, `.Qirf`, `.Kirf`, `.Dollarirf`,
%                              `.Savirf`, `.Levirf`, `.Rirf`, `.CreditDollarIrf`,
%                              and `.Laborirf`.
%   shock_type [char|string] - One of 'e_Rf', 'e_z', or 'e_x'.
%   out_pdf    [char|string] - Output PDF filepath (empty to skip saving).
%
% Outputs:
%   fig [Figure] - MATLAB figure handle (closed after saving if `out_pdf` provided).

    tt = series.tt;
    fig = figure('Visible', 'off');

    subplot(5, 3, 1);
    switch char(shock_type)
        case 'e_Rf'
            plot(tt, series.Rf * 400, tt, series.Rf * 400, '--');
            title('Rf');
            ylabel('$\Delta \% (APR)$');
        case 'e_z'
            plot(tt, series.zirf * 100, tt, series.zirf * 100, '--');
            title('Productivity');
            ylabel('$\Delta \%$');
        case 'e_x'
            plot(tt, series.xirf * 100, tt, series.xirf * 100, '--');
            title('Export Demand');
            ylabel('$\Delta \%$');
        otherwise
            error('hhdoll:plot_irf_paper:UnknownShock', 'Unknown shock_type: %s', char(shock_type));
    end
    legend('Benchmark', 'No Dollarization');
    axis tight;

    % Note: Levirf and Laborirf scaling (1 vs 100) preserved verbatim from legacy PlotIrfPaper.m
    panels = { ...
        2,  'Cirf',            100, 'C',                     '$\Delta \%$'; ...
        3,  'Yirf',            100, 'Y',                     '$\Delta \%$'; ...
        4,  'NXirf',           100, 'NX',                    '$100 \times NX/Y$'; ...
        5,  'Iirf',            100, 'I',                     '$\Delta \%$'; ...
        6,  'Sirf',            100, 'S',                     '$\Delta \%$'; ...
        7,  'Nirf',            100, 'Net Worth',             '$\Delta \%$'; ...
        8,  'Qirf',            100, 'Q',                     '$\Delta \%$'; ...
        9,  'Kirf',            100, 'Capital',               '$\Delta \%$'; ...
        10, 'Dollarirf',       100, 'Deposit Dollarization', '$\Delta \%$'; ...
        11, 'Savirf',          100, 'Total Savings',         '$\Delta \%$'; ...
        12, 'Levirf',            1, 'Leverage',              '$\Delta \%$'; ...
        13, 'Rirf',            400, 'Local Interest Rate',   '$\Delta \% (APR)$'; ...
        14, 'CreditDollarIrf', 100, 'Credit Dollarization',  '$\Delta \%$'; ...
        15, 'Laborirf',          1, 'Labor',                 '$\Delta \%$'};

    for k = 1:size(panels, 1)
        subplot(5, 3, panels{k, 1});
        vals = series.(panels{k, 2}) * panels{k, 3};
        plot(tt, vals(1, :), tt, vals(2, :), '--');
        title(panels{k, 4});
        axis tight;
        ylabel(panels{k, 5});
    end

    if ~isempty(out_pdf)
        hhdoll.plot.save_pdf(fig, out_pdf, 1.2, 'long');
        close(fig);
    end
end
