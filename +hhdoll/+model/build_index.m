function idx = build_index(M_)
% BUILD_INDEX Precompute name-to-index lookup maps for Dynare variables and parameters.
%
% Purpose:
%   Replaces slow, deprecated `strmatch(..., 'exact')` calls inside loops
%   with O(1) integer field lookups (`idx.endo.Y`, `idx.exo.e_Rf`,
%   `idx.param.gamma_e`). Trims whitespace defensively to avoid legacy
%   trailing-space bugs.
%
% Inputs:
%   M_ [struct] - Dynare model metadata struct containing `endo_names`,
%                 `exo_names`, and `param_names`.
%
% Outputs:
%   idx [struct] - Struct with fields `.endo`, `.exo`, and `.param`, each
%                  mapping symbol names to 1-based integer indices.

    idx = struct();
    idx.endo  = cell_to_index_map(M_.endo_names);
    idx.exo   = cell_to_index_map(M_.exo_names);
    idx.param = cell_to_index_map(M_.param_names);
end

function map = cell_to_index_map(names)
    map = struct();
    if ischar(names)
        names = cellstr(names);
    end
    for i = 1:numel(names)
        key = strtrim(char(names{i}));
        if isvarname(key)
            map.(key) = i;
        end
    end
end
