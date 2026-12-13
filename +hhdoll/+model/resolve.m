function [model_out, info] = resolve(model_in, param_updates)
% RESOLVE Re-solve deterministic steady state and 3rd-order decision rules.
%
% Purpose:
%   Dynare version-agnostic wrapper around Dynare's `resol()` supporting
%   Dynare 4.x, 5.x, 6.x, and 7.x automatically. Applies optional validated
%   parameter overrides without mutating `model_in` and returns a clean
%   updated `model_out` struct.
%
% Inputs:
%   model_in      [struct] - Compiled model struct from compile_model().
%   param_updates [struct] - Optional struct of parameter overrides applied
%                            via hhdoll.model.set_params().
%
% Outputs:
%   model_out [struct] - Updated model struct with refreshed `.oo_.dr` and
%                        `.oo_.steady_state` (when info(1) == 0).
%   info      [double] - Dynare status code vector (info(1) == 0 indicates
%                        successful steady-state and BK solution).

    if nargin >= 2 && ~isempty(param_updates)
        model_out = hhdoll.model.set_params(model_in, param_updates);
    else
        model_out = model_in;
    end

    M_       = model_out.M_;
    options_ = model_out.options_;
    oo_      = model_out.oo_;

    n_in = nargin('resol');
    if n_in >= 7
        % Dynare 6.x / 7.x signature:
        % [dr, info, params] = resol(check_flag, M_, options_, dr_in, endo_ss, exo_ss, exo_det_ss)
        [dr, info, params_out] = resol(0, M_, options_, oo_.dr, ...
            oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        if info(1) == 0
            oo_.dr = dr;
            oo_.steady_state = dr.ys;
            M_.params = params_out;
        end
    else
        % Dynare 4.x / 5.x signature:
        n_out = nargout('resol');
        if n_out == 5
            [dr, info, M_, options_, oo_] = resol(0, M_, options_, oo_);
        else
            [dr, info, M_, oo_] = resol(0, M_, options_, oo_);
        end
        if info(1) == 0
            oo_.dr = dr;
        end
    end

    model_out.M_       = M_;
    model_out.options_ = options_;
    model_out.oo_      = oo_;
end
