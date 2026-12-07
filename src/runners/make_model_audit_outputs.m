%% =========================================================================
%%  make_model_audit_outputs.m — implementation diagnostic checks
%% =========================================================================
%%  Not reported in the dissertation. Records two implementation checks that
%%  support the quantitative results in Chapter 5 (Quantitative Results) and
%%  Chapter 3 (Welfare):
%%
%%    1. Unconstrained matching: Dynare imposes M = u*m(theta) without the
%%       M <= V cap. This diagnostic checks that the cap is not binding along
%%       the reported IRFs (Chapter 5, fig:irf_mu / fig:irf_kappa / fig:irf_gammaV).
%%    2. BGP derivative path: the local diagnostic D(s*_CE) (Chapter 3, eq:Dce)
%%       uses a CE BGP reconstruction path for dWflow/ds. This diagnostic
%%       compares alternative paths and reports the resulting change in D.
%%
%%  Outputs (to outputs/welfare/):
%%    model_audit_checks.txt
%%    model_audit_matching_cap.csv
%%    model_audit_derivative_paths.csv
%%
%%  Inputs:  none (calibration from params.m; runs Dynare via run_dynare_model).
%%  Paper exhibit: none directly; supports the exhibits listed above.
%%  One Dynare solve.
%% =========================================================================

cfg = params();
p = cfg.calibration;
out_dir = cfg.runtime.welfare_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

dynare_results = run_dynare_model(cfg);
cap_rows = matching_cap_audit(dynare_results);
derivative_rows = derivative_path_audit(cfg, p);

write_matching_cap_csv(fullfile(out_dir, 'model_audit_matching_cap.csv'), cap_rows);
write_derivative_paths_csv(fullfile(out_dir, 'model_audit_derivative_paths.csv'), derivative_rows);
write_text_summary(fullfile(out_dir, 'model_audit_checks.txt'), cap_rows, derivative_rows);

fprintf('Model audit checks written to %s\n', out_dir);
print_matching_cap(cap_rows);
print_derivative_paths(derivative_rows);

function rows = matching_cap_audit(results)
names = cellstr(results.M_.endo_names);
ss = results.oo_.steady_state;
q_ss = get_ss('q', ss, names);
shock_names = {'eps_mu', 'eps_kI', 'eps_gV'};

rows = repmat(empty_cap_row(), numel(shock_names), 1);
for i = 1:numel(shock_names)
    q_irf = get_irf(results.oo_, 'q', shock_names{i});
    q_path = q_ss + q_irf(:);
    max_q = max(q_path);
    % Linear extrapolation: how many standard deviations of this shock
    % (at its impact-period IRF response) would be needed to push q from
    % its steady state to the cap q = 1, holding the per-sd response fixed.
    impact = q_irf(1);
    if impact > 0
        sd_to_cap = (1 - q_ss) / impact;
    else
        sd_to_cap = Inf;
    end

    rows(i).shock = string(shock_names{i});
    rows(i).q_ss = q_ss;
    rows(i).baseline_slack = 1 - q_ss;
    rows(i).max_q_1sd = max_q;
    rows(i).min_slack_1sd = 1 - max_q;
    rows(i).sd_to_cap_impact = sd_to_cap;
    rows(i).cap_binds_1sd = double(max_q >= 1);
end
end

function rows = derivative_path_audit(cfg, p)
s_star = cfg.targets.s_star;
ce = solve_bgp_for_s(s_star, p);
assert(ce.ok, 'CE reconstruction failed at s = %.8f.', s_star);

h = 1e-5;
omega = p.beta * p.nu * p.xi * s_star^(p.xi - 1) * ce.V_welfare;

% Compares dWflow/ds computed along four different paths through s-space,
% to check that the reported D(s*_CE) is not sensitive to which path is
% used: (1) the canonical CE BGP reconstruction used everywhere else in the
% package; (2) the planner's inner-optimised path (theta re-optimised at
% each s); (3) a path holding theta fixed at its CE value (only H, u, V move
% with s); (4) a path holding H fixed at its CE value (only u, V move,
% theta implied). D_minus_current reports each alternative's deviation from
% the canonical path's D.
rows = repmat(empty_derivative_row(), 4, 1);
rows(1) = build_derivative_row('current_CE_reconstruction', ...
    centered_slope(@(s) flow_current_ce_path(s, p), s_star, h), omega, NaN);
rows(2) = build_derivative_row('planner_inner_profile', ...
    centered_slope(@(s) flow_planner_path(s, p), s_star, h), omega, rows(1).D);
rows(3) = build_derivative_row('fixed_theta_stationary', ...
    centered_slope(@(s) flow_fixed_theta_path(s, p, ce.theta), s_star, h), omega, rows(1).D);
rows(4) = build_derivative_row('fixed_H_direct_flow', ...
    centered_slope(@(s) flow_fixed_H_path(s, p, ce.H), s_star, h), omega, rows(1).D);
rows(1).D_minus_current = 0;
end

function row = build_derivative_row(path_name, dWflow_ds, omega, current_D)
row = empty_derivative_row();
row.path = string(path_name);
row.dWflow_ds = dWflow_ds;
row.Omega_g = omega;
row.D = dWflow_ds + omega;
if isfinite(current_D)
    row.D_minus_current = row.D - current_D;
end
end

function row = empty_cap_row()
row = struct( ...
    'shock', "", ...
    'q_ss', NaN, ...
    'baseline_slack', NaN, ...
    'max_q_1sd', NaN, ...
    'min_slack_1sd', NaN, ...
    'sd_to_cap_impact', NaN, ...
    'cap_binds_1sd', 0);
end

function row = empty_derivative_row()
row = struct( ...
    'path', "", ...
    'dWflow_ds', NaN, ...
    'Omega_g', NaN, ...
    'D', NaN, ...
    'D_minus_current', NaN);
end

function value = get_ss(varname, ss, names)
idx = strcmp(names, varname);
assert(any(idx), 'Missing steady-state variable %s.', varname);
value = ss(idx);
end

function series = get_irf(oo_, varname, shockname)
field = sprintf('%s_%s', varname, shockname);
assert(isfield(oo_.irfs, field), 'Missing IRF field %s.', field);
series = oo_.irfs.(field);
end

function slope = centered_slope(flow_fn, s0, h)
f_up = flow_fn(s0 + h);
f_dn = flow_fn(s0 - h);
slope = (f_up - f_dn) / (2 * h);
end

function flow = flow_current_ce_path(s, p)
res = solve_bgp_for_s(s, p);
assert(res.ok, 'CE reconstruction failed at s = %.8f.', s);
flow = res.W_flow;
end

function flow = flow_planner_path(s, p)
res = solve_planner_bgp_for_s(s, p);
assert(res.ok, 'Planner profile failed at s = %.8f.', s);
flow = res.W_flow;
end

function flow = flow_fixed_theta_path(s, p, theta)
M = p.lambda_d * s;
m_th = matching_probability(theta, p);
u = M / m_th;
V = theta * u;
H = s + V;
I = p.delta_h * H;
Y = (1 - s) + p.z0 * s^(1 + p.psi);
C = Y - 0.5 * p.kappa_I_bar * I^2 - p.gamma_V_bar * V;
flow = C - p.chi_tilde * u - p.phi0 * s^2;
end

function flow = flow_fixed_H_path(s, p, H)
V = H - s;
assert(V > 0, 'Fixed-H path has negative vacancies.');
I = p.delta_h * H;
Y = (1 - s) + p.z0 * s^(1 + p.psi);
C = Y - 0.5 * p.kappa_I_bar * I^2 - p.gamma_V_bar * V;
u = p.lambda_d * s;
flow = C - p.chi_tilde * u - p.phi0 * s^2;
end

function write_matching_cap_csv(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'shock,q_ss,baseline_slack,max_q_1sd,min_slack_1sd,sd_to_cap_impact,cap_binds_1sd\n');
for i = 1:numel(rows)
    fprintf(fid, '%s,%.10f,%.10f,%.10f,%.10f,%.10f,%d\n', ...
        char(rows(i).shock), rows(i).q_ss, rows(i).baseline_slack, ...
        rows(i).max_q_1sd, rows(i).min_slack_1sd, ...
        rows(i).sd_to_cap_impact, rows(i).cap_binds_1sd);
end
end

function write_derivative_paths_csv(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'path,dWflow_ds,Omega_g,D,D_minus_current\n');
for i = 1:numel(rows)
    fprintf(fid, '%s,%.10f,%.10f,%.10f,%.10f\n', ...
        char(rows(i).path), rows(i).dWflow_ds, rows(i).Omega_g, ...
        rows(i).D, rows(i).D_minus_current);
end
end

function write_text_summary(path, cap_rows, derivative_rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, 'MODEL AUDIT CHECKS\n');
fprintf(fid, '==================\n\n');
fprintf(fid, 'Matching cap M <= V\n');
fprintf(fid, '  Baseline q*: %.8f\n', cap_rows(1).q_ss);
fprintf(fid, '  Baseline slack 1-q*: %.8f\n', cap_rows(1).baseline_slack);
for i = 1:numel(cap_rows)
    fprintf(fid, '  %s: max q under +1sd IRF %.8f, min slack %.8f, impact sd to cap %.4f\n', ...
        char(cap_rows(i).shock), cap_rows(i).max_q_1sd, ...
        cap_rows(i).min_slack_1sd, cap_rows(i).sd_to_cap_impact);
end

fprintf(fid, '\nDerivative path comparison\n');
for i = 1:numel(derivative_rows)
    fprintf(fid, '  %s: dWflow/ds %.8f, Omega_g %.8f, D %.8f, D-current %.8f\n', ...
        char(derivative_rows(i).path), derivative_rows(i).dWflow_ds, ...
        derivative_rows(i).Omega_g, derivative_rows(i).D, ...
        derivative_rows(i).D_minus_current);
end
end

function print_matching_cap(rows)
fprintf('\nMatching cap audit\n');
fprintf('%-8s %12s %12s %12s %12s\n', 'shock', 'max_q_1sd', ...
    'min_slack', 'sd_to_cap', 'binds?');
for i = 1:numel(rows)
    fprintf('%-8s %12.8f %12.8f %12.4f %12d\n', ...
        char(rows(i).shock), rows(i).max_q_1sd, rows(i).min_slack_1sd, ...
        rows(i).sd_to_cap_impact, rows(i).cap_binds_1sd);
end
end

function print_derivative_paths(rows)
fprintf('\nDerivative path audit\n');
fprintf('%-28s %14s %14s %14s\n', 'path', 'dWflow_ds', 'D', 'D-current');
for i = 1:numel(rows)
    fprintf('%-28s %14.8f %14.8f %14.8f\n', ...
        char(rows(i).path), rows(i).dWflow_ds, rows(i).D, ...
        rows(i).D_minus_current);
end
end
