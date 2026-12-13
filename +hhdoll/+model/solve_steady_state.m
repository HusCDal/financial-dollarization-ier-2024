function [ss_vars, er, exitflag] = solve_steady_state(params, x0)
% SOLVE_STEADY_STATE Solve the baseline deterministic steady state.
%
% Purpose:
%   Solves the 3-equation nonlinear steady-state system in (K, S, omegabar_l)
%   for the calibrated baseline targets (Lbar, Cxbar, BorRat, DepRatio,
%   Omega_ss, gamma_e_ss) to determine labor disutility `xi`, baseline
%   entrepreneurial credit share `thetabar`, and initial steady-state guesses
%   for Dynare's `initval` block.
%
% Inputs:
%   params [struct] - Parameter container (from hhdoll.model.default_params)
%                     containing structural parameters and `ss_calibration`.
%   x0     [1x3]    - Optional initial guess for [K, S, omegabar_l]
%                     (default: [15, 1, 0.5]).
%
% Outputs:
%   ss_vars  [struct] - Struct of steady-state endogenous variables and
%                       derived constants (xi, mu_x, theta, dbar, fbar, etc.).
%   er       [1x3]    - Residual vector at the solution.
%   exitflag [double] - Exit flag returned by MATLAB's fsolve().

    if nargin < 2 || isempty(x0)
        x0 = [15, 1, 0.5];
    end

    opts = optimset('TolFun', 1e-10, 'TolX', 1e-10, 'Display', 'off');
    fun = @(X) steady_state_residuals(X, params);
    [x_sol, ~, exitflag] = fsolve(fun, x0, opts);
    [er, ss_vars] = steady_state_residuals(x_sol, params);

    if exitflag <= 0 || max(abs(er)) > 1e-8
        error('hhdoll:solve_steady_state:Failed', ...
            'Steady state solver failed (exitflag=%d, max|er|=%.3e).', exitflag, max(abs(er)));
    end
end

function [er, Vars] = steady_state_residuals(X, p)
    K          = X(1);
    S          = X(2);
    omegabar_l = X(3);

    alpha     = p.alpha;
    delta     = p.delta;
    beta      = p.beta;
    Rbar      = 1 / beta;
    Rfbar     = Rbar;
    gamma     = p.gamma;
    phi       = p.phi;
    varphi    = p.varphi;
    sigma     = p.sigma;
    omega     = p.omega;
    mu_z      = p.mu_z;
    mu        = p.mu;
    sigma_ent = p.sigma_ent;
    mu_e      = -sigma_ent^2 / 2;

    % Pre-calibration steady-state targets (used to pin down xi and initval)
    cal      = p.ss_calibration;
    DepRatio = cal.DepRatio;
    fRatio   = (1 - DepRatio) / DepRatio;
    lh       = cal.Lbar;
    BorRat   = cal.BorRat;
    Cxbar    = cal.Cxbar;
    Omega    = cal.Omega_ss;
    gamma_e  = cal.gamma_e_ss;

    L  = lh^Omega;
    rk = mu_z * alpha * L^(1 - alpha) * K^(alpha - 1);
    Rk = rk + 1 - delta;

    % BGG lognormal distribution terms
    yc_l    = 0.5 + 0.5 * erf((log(omegabar_l) - mu_e) / (sqrt(2) * sigma_ent));
    yp_l    = (omegabar_l * sigma_ent * sqrt(2 * pi))^(-1) * exp(-(log(omegabar_l) - mu_e)^2 / (2 * sigma_ent^2));
    z_l     = (log(omegabar_l) + sigma_ent^2 / 2) / sigma_ent;
    G_l     = 0.5 * (1 - erf(-(z_l - sigma_ent) / sqrt(2)));
    Gamma_l = omegabar_l * (1 - yc_l) + G_l;

    prem_l = Rk / Rbar;
    L_l    = 1 / (1 - prem_l * (Gamma_l - mu * G_l));
    Y      = mu_z * K^alpha * L^(1 - alpha);
    we     = (1 - alpha) * (1 - Omega) * Y;

    N   = K / L_l;
    V   = N * L_l * Rk * (1 - Gamma_l);
    f   = (K - N) / (fRatio + BorRat);
    bf  = BorRat * f;
    bL  = K - N - bf;
    def = K * Rk * G_l * mu;

    d           = f * fRatio;
    CreditRatio = bf / (bf + bL);
    Nbar        = gamma_e * V + we;
    w           = (1 - alpha) * Omega * Y / lh;
    I           = delta * K;
    cx          = Cxbar * Y;

    NXbar = (bf - f) * (Rfbar - 1);
    P     = (omega + (1 - omega) * S^(1 - sigma))^(1 / (1 - sigma));
    PC    = Y - I - NXbar - (1 - gamma_e) * V - def;
    C     = PC / P;

    Scf  = cx - NXbar;
    cf   = (1 - omega) * S^(-sigma) * P^sigma * C;
    xi   = C^(-gamma) * (w / P) * lh^(-phi);
    mu_x = cx * S^(-varphi);

    er = zeros(1, 3);
    er(1) = -(1 - yc_l) / (1 - Gamma_l) + prem_l * (1 - yc_l - mu * omegabar_l * yp_l) / (1 - prem_l * (Gamma_l - mu * G_l));
    er(2) = Scf - S * cf;
    er(3) = N - Nbar;

    Vars = struct( ...
        'K', K, 'L', L, 'lh', lh, 'N', N, 'I', I, 'C', C, 'cf', cf, ...
        'xi', xi, 'mu_x', mu_x, 'Gamma_l', Gamma_l, 'G_l', G_l, ...
        'prem_l', prem_l, 'S', S, 'P', P, 'Y', Y, 'L_l', L_l, ...
        'omegabar_l', omegabar_l, 'cx', cx, 'theta', CreditRatio, ...
        'CreditRatio', CreditRatio, 'Rk', Rk, 'rk', rk, 'V', V, ...
        'dbar', d, 'fbar', f, 'w', w, 'NX', NXbar);
end
