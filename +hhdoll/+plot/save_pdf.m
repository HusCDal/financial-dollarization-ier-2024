function save_pdf(fig, filepath, scale, orientation)
% SAVE_PDF Export a MATLAB figure to a tightly sized vector PDF.
%
% Purpose:
%   Self-contained replacement for the missing legacy `save_pdf.m` and
%   `save_pdf_long.m` utilities. Reproduces the exact archived MediaBox
%   dimensions:
%     - 'standard' (default): [4.90, 2.90] * scale inches (e.g., 529x313 pt at 1.5)
%     - 'long' (portrait A4): [8.27, 11.69] * scale inches (e.g., 715x1010 pt at 1.2)
%
% Inputs:
%   fig         [Figure]      - MATLAB figure handle.
%   filepath    [char|string] - Output PDF path (parent directories created if needed).
%   scale       [double]      - Paper size scale factor (default: 1.5).
%   orientation [char|string] - 'standard' (default) or 'long'.
%
% Outputs:
%   Writes the vector PDF file to `filepath`.

    if nargin < 3 || isempty(scale)
        scale = 1.5;
    end
    if nargin < 4 || isempty(orientation)
        orientation = 'standard';
    end

    filepath = char(filepath);
    out_dir = fileparts(filepath);
    if ~isempty(out_dir) && ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    switch lower(char(orientation))
        case 'standard'
            dims = [4.90, 2.90] * scale;
        case 'long'
            dims = [8.27, 11.69] * scale;
        otherwise
            error('hhdoll:save_pdf:InvalidOrientation', ...
                'orientation must be ''standard'' or ''long''.');
    end

    set(fig, 'PaperUnits', 'inches');
    set(fig, 'PaperPosition', [0, 0, dims(1), dims(2)]);
    set(fig, 'PaperSize', dims);
    print(fig, filepath, '-dpdf', '-vector');
end
