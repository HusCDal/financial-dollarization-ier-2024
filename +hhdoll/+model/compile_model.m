function model = compile_model(params, ss_init, build_dir)
% COMPILE_MODEL Compile simple_model.mod inside an isolated build/ folder.
%
% Purpose:
%   Runs the Dynare preprocessor and computes initial 3rd-order perturbation
%   decision rules inside `build/` so no generated files pollute the repo
%   root. Returns a self-contained `model` struct and clears Dynare globals
%   so downstream code runs cleanly without global state.
%
% Inputs:
%   params    [struct]      - Optional parameter struct (default: default_params()).
%   ss_init   [struct]      - Optional initial steady-state guesses (default:
%                             solved from params).
%   build_dir [char|string] - Optional build directory path (default: <repo_root>/build).
%
% Outputs:
%   model [struct] - Self-contained compiled model container with fields:
%                    `.M_`, `.options_`, `.oo_`, `.params`, `.idx`,
%                    `.build_dir`, `.dynare_version`.

    if nargin < 1 || isempty(params)
        [params, ss_init_default] = hhdoll.model.default_params();
    else
        ss_init_default = [];
    end
    if nargin < 2 || isempty(ss_init)
        if ~isempty(ss_init_default)
            ss_init = ss_init_default;
        else
            ss_init = hhdoll.model.solve_steady_state(params);
        end
    end
    if nargin < 3 || isempty(build_dir)
        build_dir = fullfile(hhdoll.utils.repo_root(), 'build');
    end
    build_dir = char(build_dir);

    if isempty(which('dynare'))
        error('hhdoll:compile_model:NoDynare', ...
            'Dynare was not found on the MATLAB path. Add <dynare_root>/matlab before running.');
    end

    if ~exist(build_dir, 'dir')
        mkdir(build_dir);
    end

    % Copy clean .mod source into build_dir and write flat scalar dynare_init.mat
    % (Dynare 7.0 preprocessor disallows dot-indexed struct expressions in .mod)
    mod_src = fullfile(hhdoll.utils.repo_root(), 'model', 'simple_model.mod');
    mod_dst = fullfile(build_dir, 'simple_model.mod');
    copyfile(mod_src, mod_dst);

    flat_init = struct();
    p_names = fieldnames(params);
    for k = 1:numel(p_names)
        fn = p_names{k};
        if isnumeric(params.(fn)) && isscalar(params.(fn))
            flat_init.(['p_' fn]) = params.(fn);
        end
    end
    iv_names = fieldnames(ss_init);
    for k = 1:numel(iv_names)
        fn = iv_names{k};
        if isnumeric(ss_init.(fn)) && isscalar(ss_init.(fn))
            flat_init.(['iv_' fn]) = ss_init.(fn);
        end
    end
    save(fullfile(build_dir, 'dynare_init.mat'), '-struct', 'flat_init');

    % Compile inside build_dir with guaranteed directory restoration
    orig_pwd = pwd;
    cd(build_dir);
    try
        dynare simple_model.mod noclearall
    catch ME
        cd(orig_pwd);
        rethrow(ME);
    end
    cd(orig_pwd);

    % Ensure build_dir is on MATLAB path so +simple_model derivative routines are callable
    addpath(build_dir);

    % Capture Dynare outputs from base workspace into self-contained struct
    model = struct();
    model.M_             = evalin('base', 'M_');
    model.options_       = evalin('base', 'options_');
    model.oo_            = evalin('base', 'oo_');
    model.params         = params;
    model.idx            = hhdoll.model.build_index(model.M_);
    model.build_dir      = build_dir;
    model.dynare_version = dynare_version();

    % Clear Dynare globals to eliminate global-state leakage
    clearvars -global M_ options_ oo_ estim_params_ bayestopt_ dataset_ ...
        dataset_info estimation_info ys0_ ex0_
    evalin('base', ['clear M_ options_ oo_ estim_params_ bayestopt_ dataset_ ' ...
        'dataset_info estimation_info ys0_ ex0_ tic0 p_* iv_*']);
end
