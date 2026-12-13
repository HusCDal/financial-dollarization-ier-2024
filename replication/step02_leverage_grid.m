function lev_grid = step02_leverage_grid(base_model, cfg)
% STEP02_LEVERAGE_GRID Load or compute the 15-point leverage calibration grid.
%
% Purpose:
%   Refactored replacement for `FindLeverage.m`. Provides `(gammagrid,
%   dbargrid, fbargrid)` across `Levgrid = linspace(1.6, 3, 15)` consumed
%   by `step04_policy_experiments.m` (high-leverage counterfactual) and
%   `step09_comparative_statics.m` (`gammaDeltaU.pdf`). By default loads
%   the frozen grid from `data/calibrated_params.json`; if
%   `cfg.run_leverage_grid` is true, re-solves via `lsqnonlin`.
%
% Inputs:
%   base_model [struct] - Compiled model struct.
%   cfg        [struct] - Configuration struct from config_replication().
%
% Outputs:
%   lev_grid [struct] - Struct with `.Levgrid`, `.gammagrid`, `.dbargrid`,
%                       `.fbargrid`.
%   Files written:
%     - build/leverage_grid.mat

    if cfg.run_leverage_grid
        Targets = readtable(cfg.paths.targets_xlsx);
        lev_grid = hhdoll.calib.solve_leverage_grid(base_model, Targets, linspace(1.6, 3, 15));
    else
        cal_data = jsondecode(fileread(cfg.paths.calib_json));
        lg = cal_data.leverage_grid;
        lev_grid = struct( ...
            'Levgrid',   lg.Levgrid(:)', ...
            'gammagrid', lg.gammagrid(:)', ...
            'dbargrid',  lg.dbargrid(:)', ...
            'fbargrid',  lg.fbargrid(:)');
    end

    save(fullfile(cfg.paths.build, 'leverage_grid.mat'), '-struct', 'lev_grid');
end
