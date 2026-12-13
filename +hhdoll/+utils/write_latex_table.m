function write_latex_table(filepath, lines)
% WRITE_LATEX_TABLE Write a cell array of LaTeX lines to a .tex file.
%
% Purpose:
%   Ensures parent directories exist and writes clean UTF-8 LaTeX table
%   fragments with safe file-handle cleanup.
%
% Inputs:
%   filepath [char|string] - Output path for the .tex file.
%   lines    [cell]        - Cell array of character vectors/strings (one per line).
%
% Outputs:
%   Writes the LaTeX table file to `filepath`.

    out_dir = fileparts(char(filepath));
    if ~isempty(out_dir) && ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    fid = fopen(char(filepath), 'w');
    if fid < 0
        error('hhdoll:write_latex_table:OpenFailed', 'Could not open %s for writing.', char(filepath));
    end
    cleaner = onCleanup(@() fclose(fid));

    for k = 1:numel(lines)
        fprintf(fid, '%s\n', char(lines{k}));
    end
end
