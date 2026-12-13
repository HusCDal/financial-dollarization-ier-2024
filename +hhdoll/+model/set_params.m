function target = set_params(target, updates)
% SET_PARAMS Field-validating parameter updater for params or model structs.
%
% Purpose:
%   Updates one or more named model parameters in either a standalone
%   `params` container or a compiled `model` struct (keeping `model.params`
%   and `model.M_.params` strictly synchronized). Rejects unknown parameter
%   names and non-finite values, and maintains derived parameter identities
%   (`mu_e = -sigma_ent^2/2`, `Rfbar = 1/beta`).
%
% Inputs:
%   target  [struct] - Either a `params` struct (from default_params) or a
%                      compiled `model` struct (from compile_model).
%   updates [struct] - Struct whose field names are valid parameter names
%                      and values are finite numeric scalars.
%
% Outputs:
%   target  [struct] - Updated copy of the input `params` or `model` struct.

    if isempty(updates)
        return;
    end
    if ~isstruct(updates)
        error('hhdoll:set_params:InvalidUpdates', 'updates must be a struct of parameter name/value pairs.');
    end

    is_model = isfield(target, 'M_') && isfield(target, 'idx') && isfield(target, 'params');
    if is_model
        p = target.params;
    else
        p = target;
    end

    fnames = fieldnames(updates);
    for k = 1:numel(fnames)
        name = fnames{k};
        val = updates.(name);

        if strcmp(name, 'ss_calibration')
            error('hhdoll:set_params:ReadOnlyField', 'Cannot overwrite ss_calibration via set_params.');
        end
        if ~isfield(p, name)
            error('hhdoll:set_params:UnknownParam', ...
                'Unknown parameter "%s". Check hhdoll.model.default_params() for valid names.', name);
        end
        if ~isnumeric(val) || ~isscalar(val) || ~isfinite(val)
            error('hhdoll:set_params:InvalidValue', ...
                'Parameter "%s" must be a finite numeric scalar.', name);
        end

        p.(name) = double(val);

        % Keep derived parameter identities consistent unless explicitly overridden
        if strcmp(name, 'sigma_ent') && ~isfield(updates, 'mu_e')
            p.mu_e = -p.sigma_ent^2 / 2;
        elseif strcmp(name, 'beta') && ~isfield(updates, 'Rfbar')
            p.Rfbar = 1 / p.beta;
        end
    end

    if is_model
        target.params = p;
        % Sync every Dynare parameter in M_.params using precomputed indices
        p_fields = fieldnames(target.idx.param);
        for k = 1:numel(p_fields)
            pname = p_fields{k};
            if isfield(p, pname)
                target.M_.params(target.idx.param.(pname)) = p.(pname);
            end
        end
    else
        target = p;
    end
end
