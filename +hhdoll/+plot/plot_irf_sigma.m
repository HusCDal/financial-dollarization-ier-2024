function fig = plot_irf_sigma(series, out_pdf)
% PLOT_IRF_SIGMA Generate the 3x3 benchmark volatility-shock IRF panel figure.
%
% Purpose:
%   Clean functional replacement for legacy script `plotIRFSigma.m`. Plots
%   benchmark-economy responses to a 2-s.d. foreign interest rate volatility
%   shock (`e_sigR`) and exports to PDF (`IRFSigma.pdf`).
%
% Inputs:
%   series  [struct]      - Struct containing `.tt`, `.SigR`, `.sigma_Rf`,
%                           `.Spread_irf`, `.DollarSav`, `.PesoSav`, `.Sirf`,
%                           `.Iirf`, `.Cirf`, `.Crerat`, `.TotBor_irf`, `.NXirf`.
%   out_pdf [char|string] - Output PDF filepath (empty to skip saving).
%
% Outputs:
%   fig [Figure] - MATLAB figure handle (closed after saving if `out_pdf` provided).

    tt = series.tt;
    fig = figure('Visible', 'off');

    subplot(3, 3, 1);
    plot(tt, exp(series.SigR) * series.sigma_Rf);
    title('$\sigma_R$');

    subplot(3, 3, 2);
    plot(tt, series.Spread_irf(1, :));
    title('Spread');
    ylabel('$ \%$ (APR)');

    subplot(3, 3, 3);
    plot(tt, 100 * series.DollarSav(1, :), tt, 100 * series.PesoSav(1, :));
    legend('Dollar', 'Peso');
    title('Deposits');
    ylabel('$\Delta \%$');

    subplot(3, 3, 4);
    plot(tt, 100 * series.Sirf(1, :));
    title('Exchange Rate');
    ylabel('$\Delta \%$');

    subplot(3, 3, 5);
    plot(tt, 100 * series.Iirf(1, :));
    title('I');
    yl = ylim;
    ylabel('$\Delta \%$');

    subplot(3, 3, 6);
    plot(tt, 100 * series.Cirf(1, :));
    title('C');
    ylim(yl);
    ylabel('$\Delta \%$');

    subplot(3, 3, 7);
    plot(tt, 100 * series.Crerat(1, :));
    title('Credit Dollarization');
    ylabel('$ \%$');

    subplot(3, 3, 8);
    plot(tt, 100 * series.TotBor_irf(1, :));
    title('Total Borrowing');
    ylabel('$ \%$');

    subplot(3, 3, 9);
    plot(tt, 100 * series.NXirf(1, :));
    title('NX');
    ylabel('$100 \times NX/Y$');

    if ~isempty(out_pdf)
        hhdoll.plot.save_pdf(fig, out_pdf, 1.1, 'standard');
        close(fig);
    end
end
