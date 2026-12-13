function [params, ss_init] = default_params(calibrated_json_path)
% DEFAULT_PARAMS Construct the documented baseline parameter container.
%
% Purpose:
%   Bundles all structural, financial-friction, exogenous-shock, and
%   calibrated parameters into a single self-documenting struct. Derives
%   baseline labor disutility `xi` and `thetabar` from the pre-calibration
%   steady state (matching legacy Set_Steady.m + load_Params.mod) and loads
%   the 8 calibrated moments-matched parameters (Par0) from JSON.
%
% Inputs:
%   calibrated_json_path [char|string] - Optional path to calibrated_params.json.
%                                        Defaults to <repo_root>/data/calibrated_params.json.
%
% Outputs:
%   params  [struct] - Validated parameter container with all 31 model
%                      parameters plus `ss_calibration` targets.
%   ss_init [struct] - Initial steady-state variable guesses for Dynare's
%                      `initval` block.

    if nargin < 1 || isempty(calibrated_json_path)
        calibrated_json_path = fullfile(hhdoll.utils.repo_root(), 'data', 'calibrated_params.json');
    end

    % 1. Fixed structural parameters (preferences, production, BGG frictions)
    params = struct();
    params.pii       = pi;
    params.alpha     = 0.33;               % Capital share in production
    params.delta     = 0.025;              % Quarterly capital depreciation
    params.beta      = (1.02)^(-0.25);     % Quarterly discount factor (2% annual)
    params.gamma     = 2.0;                % Risk aversion (CRRA)
    params.phi       = 7.7;                % Inverse Frisch labor elasticity
    params.varphi    = 1.0;                % Export demand exchange-rate elasticity
    params.sigma     = 1.5;                % Home/foreign consumption elasticity
    params.omega     = 0.7;                % Home bias in consumption basket
    params.mu_z      = 1.0;                % Steady-state TFP level
    params.mu        = 0.12;               % BGG monitoring/default cost
    params.sigma_ent = 0.26;               % Entrepreneur idiosyncratic shock std
    params.mu_e      = -params.sigma_ent^2 / 2;
    params.Rfbar     = 1 / params.beta;    % Steady-state foreign gross interest rate

    % Portfolio adjustment cost parameters (load_Params.mod sets eps = 10 * 1e-4)
    params.eps       = 1e-3;
    params.eps2      = 0.0;

    % Exogenous shock persistence and foreign-rate volatility parameters
    params.sigma_Rf  = 0.002;              % Foreign interest rate shock std
    params.sigsigR   = 0.29;               % Foreign-rate volatility shock std
    params.rho       = 0.95;               % Persistence of TFP (z) and export (x) shocks
    params.rho_R     = 0.95;               % Persistence of foreign rate (Rf)
    params.rho_sig_R = 0.88;               % Persistence of stochastic volatility (sigR)

    % Pre-calibration steady-state targets used to pin down `xi` & `initval`
    params.ss_calibration = struct( ...
        'Lbar',       0.33, ...
        'Cxbar',      0.25, ...
        'BorRat',     1.15, ...
        'DepRatio',   0.40, ...
        'Omega_ss',   0.99, ...
        'gamma_e_ss', 0.99);

    % Solve baseline steady state for xi, thetabar, and Dynare initval guesses
    ss_init = hhdoll.model.solve_steady_state(params);
    params.xi       = ss_init.xi;
    params.thetabar = ss_init.theta;

    % 2. Overlay calibrated parameters (Par0) from JSON
    cal_data = jsondecode(fileread(char(calibrated_json_path)));
    Par0 = cal_data.Par0;

    params.sigma_z = Par0(1);              % TFP shock std
    params.sigma_x = Par0(2);              % Export demand shock std
    params.psi     = Par0(3);              % Investment adjustment cost
    params.gamma_e = Par0(4);              % Entrepreneur survival probability
    params.dbar    = Par0(5);              % Target peso deposits
    params.fbar    = Par0(6);              % Target dollar deposits
    params.mu_x    = Par0(7);              % Mean export demand shifter
    params.Omega   = Par0(8);              % Household labor share
end
