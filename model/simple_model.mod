/*
 * simple_model.mod
 *
 * Purpose:
 *   Dynare specification of the small open-economy DSGE model with
 *   household deposit dollarization and Bernanke-Gertler-Gilchrist (BGG)
 *   financial frictions across local- and foreign-currency corporate credit.
 *   Compiled into build/ by hhdoll.model.compile_model().
 *
 * Inputs:
 *   - dynare_init.mat (generated inside build/ by hhdoll.model.compile_model,
 *     containing scalar struct fields for parameters and initial steady-state
 *     guesses).
 *
 * Outputs:
 *   - Dynare reduced-form 3rd-order perturbation decision rules (oo_.dr),
 *     steady state (oo_.steady_state), and model metadata (M_, options_)
 *     written inside build/.
 */

var Y, C, cf, cx, f, d, K, lh, I, S, P, w, Rk, Q, x, z, Rf, NX, R, Spread,
    M, N, L_d, L_f, Gamma_l, Gamma_f, omegabar_f, omegabar_l, G_f, G_l,
    theta, V, U, sigR, Default_f, Default_l;

varexo e_z, e_x, e_Rf, e_sigR;

parameters alpha, delta, gamma, phi, varphi, sigma, mu_z, omega, beta, xi, mu_x,
           fbar, dbar, eps, psi, eps2,
           mu, sigma_ent, mu_e, Omega, gamma_e,
           sigma_x, sigma_z, sigma_Rf, rho, rho_R, sigsigR, rho_sig_R,
           pii, thetabar, Rfbar;

% Load clean, flat scalar parameters and initial steady-state guesses
load dynare_init.mat;

alpha     = p_alpha;
delta     = p_delta;
gamma     = p_gamma;
phi       = p_phi;
varphi    = p_varphi;
sigma     = p_sigma;
mu_z      = p_mu_z;
omega     = p_omega;
beta      = p_beta;
xi        = p_xi;
mu_x      = p_mu_x;
fbar      = p_fbar;
dbar      = p_dbar;
eps       = p_eps;
psi       = p_psi;
eps2      = p_eps2;
mu        = p_mu;
sigma_ent = p_sigma_ent;
mu_e      = p_mu_e;
Omega     = p_Omega;
gamma_e   = p_gamma_e;
sigma_x   = p_sigma_x;
sigma_z   = p_sigma_z;
sigma_Rf  = p_sigma_Rf;
rho       = p_rho;
rho_R     = p_rho_R;
sigsigR   = p_sigsigR;
rho_sig_R = p_rho_sig_R;
pii       = p_pii;
thetabar  = p_thetabar;
Rfbar     = p_Rfbar;

model;

// Financial Frictions (BGG contracting in local and foreign currency)
#z_l    = (log(omegabar_l(-1)) + sigma_ent^2/2) / sigma_ent;
#z_lp1  = (log(omegabar_l) + sigma_ent^2/2) / sigma_ent;

#G_lp1  = 0.5 * (1 - erf(-(z_lp1 - sigma_ent) / sqrt(2)));
#yc_l   = 0.5 + 0.5 * erf((log(omegabar_l(-1)) - mu_e) / (sqrt(2) * sigma_ent));
#yc_lp1 = 0.5 + 0.5 * erf((log(omegabar_l) - mu_e) / (sqrt(2) * sigma_ent));
#yp_l   = (omegabar_l(-1) * sigma_ent * sqrt(2 * pii))^(-1) * exp(-(log(omegabar_l(-1)) - mu_e)^2 / (2 * sigma_ent^2));
#yp_lp1 = (omegabar_l * sigma_ent * sqrt(2 * pii))^(-1) * exp(-(log(omegabar_l) - mu_e)^2 / (2 * sigma_ent^2));

#z_f    = (log(omegabar_f(-1) * S / S(-1)) + sigma_ent^2/2) / sigma_ent;
#z_fp1  = (log(omegabar_f * S(+1) / S) + sigma_ent^2/2) / sigma_ent;

#G_fp1  = 0.5 * (1 - erf(-(z_fp1 - sigma_ent) / sqrt(2)));
#yc_f   = 0.5 + 0.5 * erf((log(omegabar_f(-1) * S / S(-1)) - mu_e) / (sqrt(2) * sigma_ent));
#yc_fp1 = 0.5 + 0.5 * erf((log(omegabar_f * S(+1) / S) - mu_e) / (sqrt(2) * sigma_ent));
#yp_f   = (omegabar_f(-1) * S / S(-1) * sigma_ent * sqrt(2 * pii))^(-1) * exp(-(log(omegabar_f(-1) * S / S(-1)) - mu_e)^2 / (2 * sigma_ent^2));
#yp_fp1 = (omegabar_f * S(+1) / S * sigma_ent * sqrt(2 * pii))^(-1) * exp(-(log(omegabar_f * S(+1) / S) - mu_e)^2 / (2 * sigma_ent^2));

#prem_l = Rk(+1) / R;
#prem_f = Rk(+1) / ((Rf * S(+1) / S));
#le     = 1;
#we     = (1 - alpha) * (1 - Omega) * Y / le;
#L      = lh^Omega * le^(1 - Omega);

G_f     = 0.5 * (1 - erf(-(z_f - sigma_ent) / sqrt(2)));
G_l     = 0.5 * (1 - erf(-(z_l - sigma_ent) / sqrt(2)));
Gamma_l = omegabar_l(-1) * (1 - yc_l) + G_l;
Gamma_f = omegabar_f(-1) * S / S(-1) * (1 - yc_f) + G_f;

(((1 - yc_fp1) * S(+1) / S)) / ((1 - Gamma_f(+1))) = L_f * prem_f * (((1 - yc_fp1) * S(+1) / S - mu * omegabar_f * (S(+1) / S)^2 * yp_fp1));
(1 - yc_lp1) / (1 - Gamma_l(+1)) = L_d * prem_l * (1 - yc_lp1 - mu * omegabar_l * yp_lp1);
0 = -(1 - Gamma_l(+1)) * L_d / P(+1) + (1 - Gamma_f(+1)) * L_f / P(+1) - eps2 * (theta - thetabar);

L_f = (1 - prem_f * (Gamma_f(+1) - mu * G_fp1))^(-1);
L_d = (1 - prem_l * (Gamma_l(+1) - mu * G_lp1))^(-1);

V = Rk * N(-1) * ((1 - Gamma_l) * L_d(-1) * (1 - theta(-1)) + ((1 - Gamma_f)) * theta(-1) * L_f(-1));
N = gamma_e * V + we;

// Household preferences & capital adjustment costs
#lam1      = C(+1)^(-gamma) / P(+1);
#lam       = C^(-gamma) / P;
#ff        = psi / 2 * (I / I(-1) - 1)^2;
#ffp1      = psi / 2 * (I(+1) / I - 1)^2;
#ffprime   = psi * (I / I(-1) - 1);
#ffprimep1 = psi * (I(+1) / I - 1);
#ch        = omega * C * P^sigma;
#rk        = z * alpha * K(-1)^(alpha - 1) * L^(1 - alpha);

lam * (1 + (d - dbar) * eps) = beta * (lam1 * R);
lam * (1 + (f - fbar) * eps) = beta * (lam1 * Rf * S(+1) / S);

xi * lh^phi * C^gamma = w / P;
cf = (1 - omega) * S^(-sigma) * P^sigma * C;

K  = (1 - delta) * K(-1) + I * (1 - ff);
cx = S^varphi * x;
P  = (omega + (1 - omega) * S^(1 - sigma))^(1 / (1 - sigma));
Rk = (rk + Q * (1 - delta)) / Q(-1);
w  = (1 - alpha) * Omega * Y / lh;

// Market Clearing & Balance of Payments
d     = (1 - theta) * N * (L_d - 1);
Q * K = (1 - theta) * N * L_d + theta * N * L_f;
Q     = (1 - M * Q(+1) * ffprimep1 * (I(+1) / I)^2) / (1 - ff - ffprime * I / I(-1));
NX    = cx - S * cf;

P * C + d + f = d(-1) * R(-1) + w * lh + (f(-1) / S(-1)) * S * Rf(-1);

#IntPayments = (Gamma_f - mu * G_f) * Rk * theta(-1) * N(-1) * L_f(-1) / S;
NX = f - f(-1) * Rf(-1) * S / S(-1) - theta * N * (L_f - 1) + IntPayments * S;

Y = z * K(-1)^alpha * L^(1 - alpha);

// Exogenous Shock Processes
log(x) = log(mu_x) * (1 - rho) + rho * log(x(-1)) + sigma_x * e_x;
log(z) = log(mu_z) * (1 - rho) + rho * log(z(-1)) + sigma_z * e_z;
Rf     = 1 / beta * (1 - rho_R) + rho_R * Rf(-1) + exp(sigR) * sigma_Rf * e_Rf;
sigR   = rho_sig_R * sigR(-1) + sigsigR * e_sigR;

// Auxiliary Definitions
Spread    = R * P / P(+1) - Rf * (S(+1) / P(+1)) / (S / P);
U         = (C^(1 - gamma) - 1) / (1 - gamma) - xi * lh^(1 + phi) / (1 + phi) + beta * U(+1);
M         = beta * lam1 / lam;
Default_f = yc_f;
Default_l = yc_l;

end;

shocks;
    var e_z = 1;
    var e_x = 1;
    var e_Rf = 1;
    var e_sigR = 1;
end;

initval;
    Y          = iv_Y;
    C          = iv_C;
    cf         = iv_cf;
    cx         = iv_cx;
    f          = fbar;
    d          = dbar;
    lh         = iv_lh;
    I          = iv_I;
    S          = iv_S;
    P          = iv_P;
    w          = iv_w;
    K          = iv_K;
    Rk         = iv_Rk;
    Q          = 1;
    x          = iv_mu_x;
    z          = mu_z;
    Rf         = 1 / beta;
    NX         = iv_NX;
    R          = 1 / beta;
    Spread     = 0;
    M          = beta;
    N          = iv_N;
    L_d        = iv_L_l;
    L_f        = iv_L_l;
    Gamma_l    = iv_Gamma_l;
    Gamma_f    = iv_Gamma_l;
    omegabar_f = iv_omegabar_l;
    omegabar_l = iv_omegabar_l;
    G_l        = iv_G_l;
    G_f        = iv_G_l;
    theta      = iv_theta;
    V          = iv_V;
    U          = ((iv_C^(1 - gamma) - 1) / (1 - gamma) - xi * iv_lh^(1 + phi) / (1 + phi)) / (1 - beta);
    sigR       = 0;
end;

steady;
check;
stoch_simul(order=3, pruning, nograph, nomoments, nofunctions, irf=0, periods=0);
