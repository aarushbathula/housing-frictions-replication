%% =========================================================================
%%  diagnostic_log_agglomeration.m - dry-run log agglomeration robustness check
%% =========================================================================
%%  Not part of the canonical replication run. Not reported automatically.
%%  Compares the baseline power agglomeration kernel with a local diagnostic
%%  that uses:
%%      wage/productivity = z0 * (1 + psi * log(s))
%%      urban output      = z0 * s * (1 + psi * log(s)).
%%
%%  Calibration targets are held fixed at s* = 0.85, V*/H* = 0.07,
%%  theta* = 0.35. Internal BGP parameters are recalibrated under the log
%%  kernel where needed, then D(s*_CE) = dWflow/ds + Omega^g is evaluated
%%  with the same centred-difference step as local_wedge_diagnostic.
%%
%%  Inputs: none. Outputs: none returned; prints a comparison table to the console.
%%  Paper exhibit: none; robustness check only. The local functions below are
%%           a self-contained log-kernel duplicate of calibrate_bgp_targets.m
%%           and solve_bgp_for_s.m (see those files for the closed-form/root-
%%           finding logic, which is unchanged here apart from the kernel).
%% =========================================================================

this_file = mfilename('fullpath');
diag_dir = fileparts(this_file);
src_dir = fileparts(diag_dir);
addpath(fullfile(src_dir, 'config'));
addpath(fullfile(src_dir, 'helpers'));

cfg = params();
base_c = calibrate_bgp_targets();
log_c = calibrate_log_bgp_targets();

base_p = base_c.calibration;
log_p = log_c.calibration;
s_star = log_c.targets.s_star;

base_diag = local_wedge_diagnostic(s_star, base_p);
log_diag = local_log_wedge_diagnostic(s_star, log_p);
log_ce = solve_log_bgp_for_s(s_star, log_p);

assert(base_diag.ok, 'Baseline local diagnostic failed.');
assert(log_diag.ok, 'Log-kernel local diagnostic failed.');
assert(log_ce.ok, 'Log-kernel CE reconstruction failed.');

fprintf('\nLOG AGGLOMERATION DRY-RUN DIAGNOSTIC\n');
fprintf('%s\n', repmat('-', 1, 68));
fprintf('Kernel: urban wage/productivity = z0 * (1 + psi * log(s))\n');
fprintf('        urban output            = z0 * s * (1 + psi * log(s))\n');
fprintf('Targets held fixed: s* = %.2f, V*/H* = %.2f, theta* = %.2f\n', ...
    log_c.targets.s_star, log_c.targets.vacancy_share, log_c.targets.theta_star);
fprintf('%s\n', repmat('-', 1, 68));
fprintf('%-34s %16s %16s\n', 'Quantity', 'Baseline', 'Log kernel');
fprintf('%-34s %16.10f %16.10f\n', 'z0', base_p.z0, log_p.z0);
fprintf('%-34s %16.10f %16.10f\n', 'kappa_I_bar', base_p.kappa_I_bar, log_p.kappa_I_bar);
fprintf('%-34s %16.10f %16.10f\n', 'mu_bar', base_p.mu_bar, log_p.mu_bar);
fprintf('%-34s %16.10f %16.10f\n', 'CE W_flow', solve_bgp_for_s(s_star, base_p).W_flow, log_ce.W_flow);
fprintf('%-34s %16.10f %16.10f\n', 'dWflow/ds', base_diag.dWflow_ds, log_diag.dWflow_ds);
fprintf('%-34s %16.10f %16.10f\n', 'Omega^g', base_diag.Omega_g, log_diag.Omega_g);
fprintf('%-34s %16.10f %16.10f\n', 'D(s*_CE)', base_diag.D_ce, log_diag.D_ce);
fprintf('%-34s %16.10f %16.10f\n', 'D - baseline reference', 0.0, log_diag.D_ce - base_diag.D_ce);
fprintf('%s\n\n', repmat('-', 1, 68));

function calibrated = calibrate_log_bgp_targets()
extern = struct( ...
    'beta',        0.96, ...
    'delta_h',     0.02, ...
    'delta',       0.05, ...
    'eta',         0.50, ...
    'phi',         0.50, ...
    'psi',         0.05, ...
    'nu',          0.013894, ...
    'xi',          0.70, ...
    'gamma_V_bar', 0.010000, ...
    'chi_tilde',   0.020000, ...
    'phi0',        0.100000, ...
    'matching_form', 'exponential');

targets = struct( ...
    's_star',          0.85, ...
    'vacancy_share',   0.07, ...
    'theta_star',      0.35);

extern.lambda_d = extern.delta_h + (1 - extern.delta_h) * extern.delta;

bgp = target_bgp_objects(extern, targets);
values = recover_log_internal_parameters(extern, bgp);

calibration = extern;
calibration.z0 = values.z0;
calibration.mu_bar = values.mu_bar;
calibration.kappa_I_bar = values.kappa_I_bar;

calibrated = struct( ...
    'calibration', calibration, ...
    'targets', targets, ...
    'bgp', bgp, ...
    'values', values);
end

function bgp = target_bgp_objects(p, t)
s = t.s_star;
H = s / (1 - t.vacancy_share);
V = H - s;
u = V / t.theta_star;
M = p.lambda_d * s;
q = M / V;
pi_m = M / u;
I = p.delta_h * H;
g = p.nu * s^p.xi;
beta_g = p.beta * (1 + g);
rho = beta_g * (1 - p.delta_h);
W_R = 1 / (1 - beta_g);

bgp = struct( ...
    's', s, ...
    'H', H, ...
    'V', V, ...
    'u', u, ...
    'theta', t.theta_star, ...
    'M', M, ...
    'q', q, ...
    'pi_m', pi_m, ...
    'iota', u - p.lambda_d * s, ...
    'I', I, ...
    'g', g, ...
    'beta_g', beta_g, ...
    'rho', rho, ...
    'W_R', W_R, ...
    'W_S', W_R);
end

function values = recover_log_internal_parameters(p, bgp)
mu_bar = invert_matching_efficiency(bgp.pi_m, bgp.theta, p.eta, p.matching_form);

W_gap = (bgp.W_R - (1 - p.chi_tilde) - bgp.beta_g * (1 - bgp.pi_m) * bgp.W_R) ...
    / (bgp.beta_g * bgp.pi_m) - bgp.W_R;
W_U = bgp.W_R + W_gap;

[r_tilde, J_F, J_V] = landlord_block(bgp.q, W_gap, p, bgp.rho);
assert(J_V > 0, 'Log-kernel calibration requires positive J_V.');

productivity = log_productivity(bgp.s, p);
assert(productivity > 0, 'Log-kernel productivity is non-positive at s*.');

z0 = (W_U - bgp.beta_g * ((1 - p.lambda_d) * W_U + p.lambda_d * bgp.W_R) ...
    + r_tilde + p.phi0 * bgp.s) / productivity;

kappa_I_bar = bgp.beta_g * J_V / bgp.I;
assert(kappa_I_bar > 0, 'Log-kernel calibration requires positive kappa_I_bar.');

Y_tilde = (1 - bgp.s) + z0 * bgp.s * productivity;
C_tilde = Y_tilde - 0.5 * kappa_I_bar * bgp.I^2 - p.gamma_V_bar * bgp.V;
W_agg = C_tilde - p.chi_tilde * bgp.u - p.phi0 * bgp.s^2;

values = struct( ...
    'mu_bar', mu_bar, ...
    'z0', z0, ...
    'kappa_I_bar', kappa_I_bar, ...
    'W_U', W_U, ...
    'r_tilde', r_tilde, ...
    'J_F', J_F, ...
    'J_V', J_V, ...
    'Y_tilde', Y_tilde, ...
    'C_tilde', C_tilde, ...
    'W_agg', W_agg);
end

function diag = local_log_wedge_diagnostic(s_star, p)
ds = 1e-5;
s_up = min(0.999, s_star + ds);
s_dn = max(0.001, s_star - ds);

res_up = solve_log_bgp_for_s(s_up, p);
res_dn = solve_log_bgp_for_s(s_dn, p);
res_ce = solve_log_bgp_for_s(s_star, p);

if ~(res_up.ok && res_dn.ok && res_ce.ok)
    diag = struct('ok', false, 'dWflow_ds', NaN, 'Omega_g', NaN, 'D_ce', NaN);
    return;
end

dWflow_ds = (res_up.W_flow - res_dn.W_flow) / (s_up - s_dn);
Omega_g = growth_wedge(res_ce, p);

diag = struct( ...
    'ok', true, ...
    'dWflow_ds', dWflow_ds, ...
    'Omega_g', Omega_g, ...
    'D_ce', dWflow_ds + Omega_g);
end

function res = solve_log_bgp_for_s(s, p)
res = struct('ok', false);

if s <= 0.001 || s >= 0.999 || log_productivity(s, p) <= 0
    return;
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

if q_val >= 1 - 1e-10 || iota_val < -1e-8 || iota_val > 1 - s + 1e-8
    return;
end

[J_V, r_tilde, linear_ok] = landlord_system_log(q_val, s, p, beta_s, rho);
if ~linear_ok
    return;
end

Y = (1 - s) + p.z0 * s * log_productivity(s, p);
C = Y - 0.5 * p.kappa_I_bar * I_val^2 - p.gamma_V_bar * V_val;
W_flow = C - p.chi_tilde * u_val - p.phi0 * s^2;
V_welfare = W_flow / (1 - beta_s);

res = struct( ...
    'ok', true, ...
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

function [theta, found_root] = find_theta_root(M, s, p, beta_s, rho)
theta = NaN;
found_root = false;
grid = linspace(0.01, 8.0, 200);
values = nan(size(grid));

for i = 1:numel(grid)
    values(i) = theta_residual(i, grid, M, s, p, beta_s, rho);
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
        theta = fzero(@(x) theta_residual_scalar(x, M, s, p, beta_s, rho), ...
            [grid(i), grid(i + 1)], opts);
        found_root = isfinite(theta);
        return;
    end
end
end

function resid = theta_residual(i, grid, M, s, p, beta_s, rho)
resid = theta_residual_scalar(grid(i), M, s, p, beta_s, rho);
end

function resid = theta_residual_scalar(theta, M, s, p, beta_s, rho)
resid = NaN;
if theta <= 0.001 || theta > 10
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

if I_val <= 0 || p.kappa_I_bar <= 0 || q_val >= 1 - 1e-10
    return;
end

[J_V, ~, ok] = landlord_system_log(q_val, s, p, beta_s, rho);
if ~ok
    return;
end

resid = p.kappa_I_bar * I_val - beta_s * J_V;
end

function [J_V, r_tilde, ok] = landlord_system_log(q_val, s, p, beta_s, rho)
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
w_urban = p.z0 * log_productivity(s, p);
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

function [r_tilde, J_F, J_V] = landlord_block(q, W_gap, p, rho)
a = 1 - rho * (1 - p.delta);
b = -rho * p.delta;
c = -rho * q;
d = 1 - rho * (1 - q);

denom_J = a * d - b * c;
assert(abs(denom_J) > 1e-12, 'Landlord block is singular at target moments.');

jf_const = b * p.gamma_V_bar / denom_J;
jf_slope = d / denom_J;
jv_const = -a * p.gamma_V_bar / denom_J;
jv_slope = -c / denom_J;

surplus_const = jf_const - jv_const;
surplus_slope = jf_slope - jv_slope;
denom_r = p.phi * surplus_slope;
assert(abs(denom_r) > 1e-12, 'Bargaining equation is singular at target moments.');

r_tilde = ((1 - p.phi) * W_gap - p.phi * surplus_const) / denom_r;
J_F = jf_const + jf_slope * r_tilde;
J_V = jv_const + jv_slope * r_tilde;
end

function value = log_productivity(s, p)
value = 1 + p.psi * log(s);
end
