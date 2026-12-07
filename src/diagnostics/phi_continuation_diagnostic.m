function results = phi_continuation_diagnostic(phi_grid, s_probe, overrides, out_basename)
%PHI_CONTINUATION_DIAGNOSTIC Audit CE solver behaviour as phi changes.
%   Not part of the canonical replication workflow and not reported in the
%   dissertation. Optional diagnostic for exploring how free-entry roots
%   and the CE equilibrium bifurcate near the baseline phi = 0.50.
%
%   RESULTS = PHI_CONTINUATION_DIAGNOSTIC() walks phi from 0.50 to 0.59 in
%   steps of 0.01 using the baseline calibration with all recovered
%   primitives held fixed. Reports all free-entry roots, tracks the
%   continuation of the high-s and low-s branches, and evaluates the
%   free-entry residual at a probe urban share.
%
%   RESULTS = PHI_CONTINUATION_DIAGNOSTIC(PHI_GRID, S_PROBE) uses the
%   supplied phi grid and probe urban share.
%
%   RESULTS = PHI_CONTINUATION_DIAGNOSTIC(..., OVERRIDES, OUT_BASENAME)
%   applies the fields in OVERRIDES to the baseline parameter struct
%   without recalibration and writes the CSV to
%   outputs/welfare/[OUT_BASENAME '.csv'].
%
%   Inputs:  phi_grid, s_probe, overrides, out_basename — all optional, see above.
%   Outputs: results — struct with baseline_phi, baseline_s, baseline_theta,
%            baseline_free_entry_slope_phi, rows (table); also written to CSV.
%   Paper exhibit: none; solver-behaviour diagnostic only.

if nargin < 1 || isempty(phi_grid)
    phi_grid = 0.50:0.01:0.59;
end
if nargin < 2 || isempty(s_probe)
    s_probe = 0.85;
end
if nargin < 3 || isempty(overrides)
    overrides = struct();
end
if nargin < 4 || isempty(out_basename)
    out_basename = 'phi_continuation_audit';
end

cfg = params();
p_base = cfg.calibration;
p_base = apply_overrides(p_base, overrides);

baseline = solve_ce_equilibrium(p_base);
assert(baseline.ok, 'Baseline CE solve failed.');

baseline_gap_slope = baseline.beta_s * baseline.pi_m * ...
    ((baseline.W_U - baseline.W_R) / p_base.phi);

n_phi = numel(phi_grid);
rows = repmat(empty_row(), n_phi, 1);

high_branch_prev = baseline.s;
low_branch_prev = NaN;
max_branch_step = 0.05;

for k = 1:n_phi
    phi_k = phi_grid(k);
    p_k = p_base;
    p_k.phi = phi_k;

    root_info = locate_ce_roots(p_k);
    probe = probe_s(p_probe_struct(s_probe), p_k);

    rows(k).phi = phi_k;
    rows(k).n_roots = numel(root_info.roots);

    if ~isempty(root_info.roots)
        rows(k).low_root = root_info.roots(1);
        rows(k).high_root = root_info.roots(end);
    end

    if k == 1
        [rows(k).high_branch_root, rows(k).high_branch_jump] = ...
            continue_branch(root_info.roots, baseline.s, max_branch_step);
        if numel(root_info.roots) >= 1
            rows(k).low_branch_root = root_info.roots(1);
            low_branch_prev = rows(k).low_branch_root;
        end
    else
        [rows(k).high_branch_root, rows(k).high_branch_jump] = ...
            continue_branch(root_info.roots, high_branch_prev, max_branch_step);
        [rows(k).low_branch_root, rows(k).low_branch_jump] = ...
            continue_branch(root_info.roots, low_branch_prev, max_branch_step);
    end

    high_branch_prev = rows(k).high_branch_root;
    low_branch_prev = rows(k).low_branch_root;

    rows(k).probe_ok = probe.ok;
    rows(k).probe_theta = probe.theta;
    rows(k).probe_residual = probe.free_entry_residual;
    rows(k).probe_WS_minus_WR = probe.WS_minus_WR;
end

results = struct();
results.baseline_phi = p_base.phi;
results.baseline_s = baseline.s;
results.baseline_theta = baseline.theta;
results.baseline_free_entry_slope_phi = baseline_gap_slope;
results.rows = struct2table(rows);

out_dir = cfg.runtime.welfare_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end
writetable(results.rows, fullfile(out_dir, [out_basename '.csv']));

fprintf('\nPhi continuation audit\n');
fprintf('Output basename: %s\n', out_basename);
fprintf('Baseline partial d(W_S-W_R)/dphi at fixed theta,S: %.6f\n', ...
    baseline_gap_slope);
fprintf('%-7s %-7s %-10s %-10s %-12s %-12s %-8s %-12s\n', ...
    'phi', 'nroot', 'low_root', 'high_root', 'high_branch', 'low_branch', ...
    'probe?', 'probe_gap');
for k = 1:height(results.rows)
    fprintf('%-7.3f %-7d %-10.4f %-10.4f %-12.4f %-12.4f %-8d %-12.6f\n', ...
        results.rows.phi(k), results.rows.n_roots(k), ...
        results.rows.low_root(k), results.rows.high_root(k), ...
        results.rows.high_branch_root(k), results.rows.low_branch_root(k), ...
        results.rows.probe_ok(k), results.rows.probe_WS_minus_WR(k));
end

function p = apply_overrides(p, overrides)
override_names = fieldnames(overrides);
for i = 1:numel(override_names)
    p.(override_names{i}) = overrides.(override_names{i});
end
end
end

function row = empty_row()
row = struct( ...
    'phi', NaN, ...
    'n_roots', 0, ...
    'low_root', NaN, ...
    'high_root', NaN, ...
    'high_branch_root', NaN, ...
    'high_branch_jump', NaN, ...
    'low_branch_root', NaN, ...
    'low_branch_jump', NaN, ...
    'probe_ok', false, ...
    'probe_theta', NaN, ...
    'probe_residual', NaN, ...
    'probe_WS_minus_WR', NaN);
end

function probe = p_probe_struct(s_probe)
probe = struct('s', s_probe);
end

function out = probe_s(probe, p)
out = struct('ok', false, 'theta', NaN, 'free_entry_residual', NaN, ...
    'WS_minus_WR', NaN);

tmp = solve_bgp_for_s_audit(probe.s, p);
if ~tmp.ok
    return;
end

[resid, diag] = free_entry_residual_at_s(probe.s, p);
out.ok = true;
out.theta = tmp.theta;
out.free_entry_residual = resid;
out.WS_minus_WR = diag.WS_minus_WR;
end

% Tracks one equilibrium root across the phi grid by nearest-neighbour
% matching to its value at the previous phi: at each step, picks whichever
% root in the new root set is closest to the branch's previous location.
% If that nearest root is further than max_step away (a discontinuous jump,
% e.g. the branch disappearing or two branches colliding), the branch is
% marked lost (NaN) rather than silently latching onto an unrelated root.
function [branch_root, jump] = continue_branch(roots, previous_root, max_step)
branch_root = NaN;
jump = NaN;

if isempty(roots) || ~isfinite(previous_root)
    return;
end

[jump, idx] = min(abs(roots - previous_root));
if jump <= max_step
    branch_root = roots(idx);
else
    jump = NaN;
end
end

function root_info = locate_ce_roots(p)
s_grid = linspace(0.05, 0.98, 1600);
resid_grid = nan(size(s_grid));

for i = 1:numel(s_grid)
    resid_grid(i) = free_entry_residual_at_s(s_grid(i), p);
end

roots = [];
opts = optimset('TolX', 1e-10, 'Display', 'off');
for i = 1:(numel(s_grid) - 1)
    r1 = resid_grid(i);
    r2 = resid_grid(i + 1);
    if ~(isfinite(r1) && isfinite(r2))
        continue;
    end
    if r1 == 0
        roots(end + 1, 1) = s_grid(i); %#ok<AGROW>
        continue;
    end
    if r1 * r2 < 0
        roots(end + 1, 1) = fzero(@(s) free_entry_residual_at_s(s, p), ...
            [s_grid(i), s_grid(i + 1)], opts); %#ok<AGROW>
    end
end

if ~isempty(roots)
    roots = sort(roots(:));
    keep = [true; abs(diff(roots)) > 1e-8];
    roots = roots(keep);
end

root_info = struct('roots', roots, 's_grid', s_grid, 'resid_grid', resid_grid);
end

function [resid, diag] = free_entry_residual_at_s(s, p)
tmp = solve_bgp_for_s_audit(s, p);

diag = struct( ...
    'W_R', NaN, ...
    'W_U', NaN, ...
    'W_S_implied', NaN, ...
    'pi_m', NaN, ...
    'WS_minus_WR', NaN);

if ~tmp.ok
    resid = NaN;
    return;
end

beta_s = tmp.beta_s;
pi_m = tmp.M / tmp.u;
W_R = 1 / (1 - beta_s);
u_U_flow = p.z0 * s^p.psi - tmp.r_tilde - p.phi0 * s;
W_U = (u_U_flow + beta_s * p.lambda_d * W_R) ...
    / (1 - beta_s * (1 - p.lambda_d));
W_S_implied = (1 - p.chi_tilde) + beta_s * ...
    (pi_m * W_U + (1 - pi_m) * W_R);

resid = W_S_implied - W_R;
diag = struct( ...
    'W_R', W_R, ...
    'W_U', W_U, ...
    'W_S_implied', W_S_implied, ...
    'pi_m', pi_m, ...
    'WS_minus_WR', W_S_implied - W_R);
end

function res = solve_bgp_for_s_audit(s, p)
res = struct('ok', false);

if s <= 0.001 || s >= 0.999
    return;
end

beta_s = p.beta * (1 + p.nu * s^p.xi);
if beta_s >= 1.0
    return;
end

rho = beta_s * (1 - p.delta_h);
M = p.lambda_d * s;

[theta, found_root] = find_theta_root_audit(M, s, p, beta_s, rho);
if ~found_root
    return;
end

m_th = matching_probability(theta, p);
u_val = M / m_th;
V_val = theta * u_val;
H_val = s + V_val;
I_val = p.delta_h * H_val;
q_val = M / V_val;

if q_val >= 1 - 1e-10
    return;
end

[J_V, r_tilde, linear_ok] = landlord_system_audit(q_val, s, p, beta_s, rho);
if ~linear_ok
    return;
end

res = struct( ...
    'ok', true, ...
    's', s, ...
    'theta', theta, ...
    'u', u_val, ...
    'V', V_val, ...
    'H', H_val, ...
    'I', I_val, ...
    'M', M, ...
    'q', q_val, ...
    'beta_s', beta_s, ...
    'r_tilde', r_tilde, ...
    'J_V', J_V);
end

function [theta, found_root] = find_theta_root_audit(M, s, p, beta_s, rho)
theta = NaN;
found_root = false;
grid = linspace(0.01, 8.0, 1200);
values = nan(size(grid));

for i = 1:numel(grid)
    values(i) = theta_residual_audit(grid(i), M, s, p, beta_s, rho);
end

opts = optimset('TolX', 1e-10, 'Display', 'off');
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
        theta = fzero(@(x) theta_residual_audit(x, M, s, p, beta_s, rho), ...
            [grid(i), grid(i + 1)], opts);
        found_root = isfinite(theta);
        return;
    end
end
end

function resid = theta_residual_audit(theta, M, s, p, beta_s, rho)
resid = NaN;
if theta <= 0.001 || theta > 10
    return;
end

m_th = matching_probability(theta, p);
if m_th <= 0
    return;
end

u_val = M / m_th;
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

[J_V, ~, ok] = landlord_system_audit(q_val, s, p, beta_s, rho);
if ~ok
    return;
end

resid = p.kappa_I_bar * I_val - beta_s * J_V;
end

function [J_V, r_tilde, ok] = landlord_system_audit(q_val, s, p, beta_s, rho)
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
