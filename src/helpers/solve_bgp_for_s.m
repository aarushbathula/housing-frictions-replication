function res = solve_bgp_for_s(s, p)
%SOLVE_BGP_FOR_S Reconstruct the CE BGP equilibrium at a given urban share s.
%   Solves the full CE BGP system from Appendix A (Model Details): recovers
%   theta, H, V, u, r_tilde, J_V, and welfare flow Wflow = C - chi*u - phi0*s^2.
%   Called by local_wedge_diagnostic (Chapter 3, eq:Dce) and calibration
%   tables (Chapter 4). Supports both exponential and Cobb-Douglas matching.
%
%   Solve order: theta is found first as the root of the investment
%   first-order condition (find_theta_root, which itself calls the landlord
%   fixed point landlord_system); every other quantity (u, V, H, I, welfare)
%   is then recovered algebraically from theta and s. res.ok is false, with
%   res otherwise containing only the 'ok' field, whenever s or any
%   intermediate quantity falls outside its economically feasible range —
%   callers (e.g. local_wedge_diagnostic) must check res.ok before using res.
%
%   Inputs:  s — urban share (scalar in (0,1)). p — parameter struct (must
%            include beta, nu, xi, delta_h, lambda_d, eta, mu_bar, kappa_I_bar,
%            gamma_V_bar, z0, psi, chi_tilde, phi0, phi, delta).
%   Outputs: res — struct with field ok, and (if ok) s, H, V, theta, u, iota,
%            M, q, pi_m, I, r_tilde, J_V, Y, C, W_flow, V_welfare, g, beta_s.
%   Paper exhibit: Chapter 3 (eq:Dce) and Chapter 4 calibration tables.

res = struct('ok', false);

if s <= 0.001 || s >= 0.999
    return;
end

if ~isfield(p, 'matching_form') || isempty(p.matching_form)
    p.matching_form = 'exponential';
end

beta_s = p.beta * (1 + p.nu * s^p.xi);
if beta_s >= 1.0
    return;
end

rho = beta_s * (1 - p.delta_h);
M = p.lambda_d * s;

[theta, found_root] = find_theta_root(M, s, p, beta_s, rho);
if ~found_root
    return;
end

pi_m = matching_probability(theta, p);
if pi_m <= 0 || pi_m >= 1
    return;
end

u_val = M / pi_m;
V_val = theta * u_val;
H_val = s + V_val;
I_val = p.delta_h * H_val;
q_val = M / V_val;
iota_val = u_val - p.lambda_d * s;

if q_val >= 1 - 1e-10
    return;
end

if iota_val < -1e-8 || iota_val > 1 - s + 1e-8
    return;
end

[J_V, r_tilde, linear_ok] = landlord_system(q_val, s, p, beta_s, rho);
if ~linear_ok
    return;
end

Y = (1 - s) + p.z0 * s^(1 + p.psi);
C = Y - 0.5 * p.kappa_I_bar * I_val^2 - p.gamma_V_bar * V_val;
W_flow = C - p.chi_tilde * u_val - p.phi0 * s^2;
V_welfare = W_flow / (1 - beta_s);

res = struct( ...
    'ok', true, ...
    'mapping_type', 'ce', ...
    's', s, ...
    'H', H_val, ...
    'V', V_val, ...
    'theta', theta, ...
    'u', u_val, ...
    'iota', iota_val, ...
    'M', M, ...
    'q', q_val, ...
    'pi_m', pi_m, ...
    'I', I_val, ...
    'r_tilde', r_tilde, ...
    'J_V', J_V, ...
    'Y', Y, ...
    'C', C, ...
    'W_flow', W_flow, ...
    'V_welfare', V_welfare, ...
    'g', p.nu * s^p.xi, ...
    'beta_s', beta_s);
end

% Coarse grid scan for a sign change in the investment FOC residual, followed
% by a bracketed fzero refinement. Returns the first bracketing interval
% found scanning theta from 0.01 to 8.0, i.e. the lowest-theta root on the
% grid, not an exhaustive search over all roots.
function [theta, found_root] = find_theta_root(M, s, p, beta_s, rho)
theta = NaN;
found_root = false;
grid = linspace(0.01, 8.0, 200);
values = nan(size(grid));

for i = 1:numel(grid)
    values(i) = theta_residual(grid(i), M, s, p, beta_s, rho);
end

for i = 1:(numel(grid) - 1)
    f1 = values(i);
    f2 = values(i + 1);
    if ~isfinite(f1) || ~isfinite(f2)
        continue;
    end
    if f1 == 0
        theta = grid(i);
        found_root = true;
        return;
    end
    if f1 * f2 < 0
        opts = optimset('TolX', 1e-10, 'Display', 'off');
        theta = fzero(@(x) theta_residual(x, M, s, p, beta_s, rho), ...
            [grid(i), grid(i + 1)], opts);
        found_root = isfinite(theta);
        return;
    end
end
end

% Residual of the developer's investment first-order condition,
% kappa_I_bar*I - beta_s*J_V = 0, evaluated at a candidate theta (with u, V,
% H, I, q implied by theta via the matching identities). Returns NaN for any
% theta that implies an infeasible intermediate quantity, so the scan above
% only brackets sign changes between feasible points.
function resid = theta_residual(theta, M, s, p, beta_s, rho)
resid = NaN;
if theta <= 0.001 || theta > 10
    return;
end

pi_m = matching_probability(theta, p);
if pi_m <= 0 || pi_m >= 1
    return;
end

u_val = M / pi_m;
if u_val <= 0
    return;
end

V_val = theta * u_val;
if V_val <= 0
    return;
end

H_val = s + V_val;
I_val = p.delta_h * H_val;
if I_val <= 0 || p.kappa_I_bar <= 0
    return;
end

q_val = M / V_val;
if q_val >= 1 - 1e-10
    return;
end

[J_V, ~, ok] = landlord_system(q_val, s, p, beta_s, rho);
if ~ok
    return;
end

resid = p.kappa_I_bar * I_val - beta_s * J_V;
end

% Same closed-form technique as landlord_block in calibrate_bgp_targets.m:
% (J_F, J_V) solve a 2x2 linear system that is linear in the unknown rent
% wedge r_tilde (alpha_*/beta_* below are the const/slope coefficients of
% that affine relationship); substituting into the Nash bargaining split
% (1-phi)*(W_U - W_S) = phi*(J_F - J_V) then pins down r_tilde in closed form.
% Unlike calibrate_bgp_targets, W_U is itself expressed here as affine in
% r_tilde (alpha_U, beta_U) via the searcher's Bellman equation, since W_U is
% not fixed by a target at this stage.
function [J_V, r_tilde, ok] = landlord_system(q_val, s, p, beta_s, rho)
J_V = NaN;
r_tilde = NaN;
ok = false;

W_R = 1 / (1 - beta_s);
W_S = W_R;

a = 1 - rho * (1 - p.delta);
b = rho * p.delta;
c = 1 - rho * (1 - q_val);
d = rho * q_val;
denom_J = a * c - d * b;
if abs(denom_J) < 1e-12
    return;
end

alpha_V = -p.gamma_V_bar * a / denom_J;
beta_V = d / denom_J;
alpha_F = b * alpha_V / a;
beta_F = (1 + b * beta_V) / a;

e = 1 - beta_s * (1 - p.lambda_d);
w_urban = p.z0 * s^p.psi;
alpha_U = (w_urban - p.phi0 * s + beta_s * p.lambda_d * W_S) / e;
beta_U = -1 / e;

lhs_const = p.phi * (alpha_F - alpha_V);
lhs_r = p.phi * (beta_F - beta_V);
rhs_const = (1 - p.phi) * (alpha_U - W_S);
rhs_r = (1 - p.phi) * beta_U;
denom_r = lhs_r - rhs_r;
if abs(denom_r) < 1e-12
    return;
end

r_tilde = (rhs_const - lhs_const) / denom_r;
J_V = alpha_V + beta_V * r_tilde;
ok = isfinite(J_V) && isfinite(r_tilde) && J_V > 0;
end
