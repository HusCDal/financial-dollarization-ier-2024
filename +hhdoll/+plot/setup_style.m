function setup_style()
% SETUP_STYLE Configure publication figure defaults matching legacy figure_setup.m.
%
% Purpose:
%   Applies consistent LaTeX text/legend interpreters, colormap, line
%   widths, and Helvetica typography to MATLAB root graphics defaults
%   without calling `close all` or opening figure windows.
%
% Inputs:
%   None.
%
% Outputs:
%   Updates MATLAB root (0) default graphics properties.

    map = winter(3);
    set(0, 'DefaultLineLineWidth', 1);
    set(0, 'DefaultAxesLineStyleOrder', '-|-.|:|-o|--o|:o|-^|--^|:^');
    set(0, 'DefaultAxesColorOrder', map);
    set(0, 'DefaultAxesFontSize', 6);
    set(0, 'DefaultTextFontSize', 6);
    set(0, 'DefaultAxesFontName', 'Helvetica');
    set(0, 'DefaultTextFontName', 'Helvetica');
    set(0, 'DefaultTextFontWeight', 'normal');
    set(0, 'DefaultTextInterpreter', 'LaTex');
    set(0, 'DefaultLegendInterpreter', 'LaTex');
end
