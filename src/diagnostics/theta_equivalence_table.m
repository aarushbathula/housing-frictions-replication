%% =========================================================================
%%  theta_equivalence_table.m — Tightness profile comparison diagnostic
%% =========================================================================
%%  Not part of the canonical replication run. Produces the data underlying
%%  Table 7 (tab:theta_equivalence) in Appendix A.3 (rem:theta_equiv).
%%
%%  For each s in [0.75, 0.95] (step 0.025), compares:
%%    theta*(s)     — decentralised BGP reconstruction (solve_bgp_for_s)
%%    theta_hat(s)  — planner inner solution (solve_planner_bgp_for_s)
%%
%%  Run under two configurations:
%%    Baseline: phi = 0.50 (calibrated, Chapter 4)
%%    Hosios:   phi = 1 - epsilon(theta*_CE), the Hosios-adjusted value
%%
%%  Also reports the derivative-level robustness check (rem:theta_equiv):
%%    D(s*_CE) along CE reconstruction path vs. planner inner profile.
%%
%%  Outputs (to outputs/welfare/):
%%    theta_equivalence_sweep_baseline.csv/.tex
%%    theta_equivalence_sweep_hosios.csv/.tex
%%
%%  Inputs: none. Paper exhibit: Appendix A.3 (tab:theta_equivalence, rem:theta_equiv)
%%           — note this file lives under src/diagnostics/ but, unlike its
%%           siblings there, its output IS reported in the dissertation.
%% =========================================================================

cfg = params();
p_base = cfg.calibration;
s_star = cfg.targets.s_star;
out_dir = cfg.runtime.welfare_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

s_grid = 0.75:0.025:0.95;

%% -----------------------------------------------------------------------
%% Baseline sweep
%% -----------------------------------------------------------------------
rows_baseline = run_sweep(s_grid, p_base);
write_csv(fullfile(out_dir, 'theta_equivalence_sweep_baseline.csv'), rows_baseline);
write_tex(fullfile(out_dir, 'theta_equivalence_sweep_baseline.tex'), rows_baseline);
print_sweep('Baseline', rows_baseline, p_base.phi);

%% -----------------------------------------------------------------------
%% Derivative shift at s* (baseline)
%% -----------------------------------------------------------------------
report_derivative_shift(s_star, p_base);

%% -----------------------------------------------------------------------
%% Hosios sweep: phi = 1 - epsilon(theta*_CE)
%% -----------------------------------------------------------------------
ce_base = solve_bgp_for_s(s_star, p_base);
assert(ce_base.ok, 'CE reconstruction failed at s* = %.4f.', s_star);
eps_star = matching_tightness_elasticity(ce_base.theta, p_base);
phi_hosios = 1 - eps_star;
fprintf('\nHosios phi = 1 - epsilon(theta*_CE) = 1 - %.6f = %.6f\n', eps_star, phi_hosios);

p_hosios = p_base;
p_hosios.phi = phi_hosios;

rows_hosios = run_sweep(s_grid, p_hosios);
write_csv(fullfile(out_dir, 'theta_equivalence_sweep_hosios.csv'), rows_hosios);
write_tex(fullfile(out_dir, 'theta_equivalence_sweep_hosios.tex'), rows_hosios);
print_sweep('Hosios', rows_hosios, phi_hosios);

fprintf('\nOutputs written to %s\n', out_dir);

%% -----------------------------------------------------------------------
%% Core sweep function
%% -----------------------------------------------------------------------
function rows = run_sweep(s_grid, p)
n = numel(s_grid);
rows = repmat(empty_row(), n, 1);
for k = 1:n
    s_k = s_grid(k);
    rows(k).s = s_k;

    ce = solve_bgp_for_s(s_k, p);
    sp = solve_planner_bgp_for_s(s_k, p);

    if ce.ok
        rows(k).theta_ce  = ce.theta;
        rows(k).ce_feasible = true;
    end
    if sp.ok
        rows(k).theta_hat = sp.theta;
    end
    if ce.ok && sp.ok
        rows(k).abs_diff = abs(ce.theta - sp.theta);
    end
end
end

%% -----------------------------------------------------------------------
%% Derivative shift report
%% -----------------------------------------------------------------------
function report_derivative_shift(s_star, p)
diag_ce = local_wedge_diagnostic(s_star, p);
assert(diag_ce.ok, 'CE wedge diagnostic failed at s* = %.4f.', s_star);

h = 1e-5;
sp_up = solve_planner_bgp_for_s(s_star + h, p);
sp_dn = solve_planner_bgp_for_s(s_star - h, p);
assert(sp_up.ok && sp_dn.ok, 'Planner profile failed near s* = %.4f.', s_star);

dWflow_planner = (sp_up.W_flow - sp_dn.W_flow) / (2 * h);
ce_star = solve_bgp_for_s(s_star, p);
D_planner = dWflow_planner + growth_wedge(ce_star, p);
shift = D_planner - diag_ce.D_ce;

fprintf('\nDerivative shift at s* = %.4f (rem:theta_equiv)\n', s_star);
fprintf('  D(CE reconstruction):  %.6f\n', diag_ce.D_ce);
fprintf('  D(planner profile):    %.6f\n', D_planner);
fprintf('  Shift:                 %.6f\n', shift);
end

%% -----------------------------------------------------------------------
%% Print helper
%% -----------------------------------------------------------------------
function print_sweep(label, rows, phi_val)
feasible = [rows.ce_feasible];
diffs    = [rows.abs_diff];
diffs_ok = diffs(feasible & isfinite(diffs));

fprintf('\n--- %s sweep (phi = %.4f) ---\n', label, phi_val);
fprintf('%-7s %-12s %-12s %-12s %-10s\n', 's', 'theta*(s)', 'theta_hat(s)', '|Dtheta|', 'CE feasible');
for k = 1:numel(rows)
    r = rows(k);
    if r.ce_feasible
        fprintf('%-7.3f %-12.6f %-12.6f %-12.6f Yes\n', ...
            r.s, r.theta_ce, r.theta_hat, r.abs_diff);
    else
        theta_hat_str = '       --   ';
        if isfinite(r.theta_hat)
            theta_hat_str = sprintf('%-12.6f', r.theta_hat);
        end
        fprintf('%-7.3f %-12s %-12s %-12s No\n', r.s, '--', theta_hat_str, '--');
    end
end
if ~isempty(diffs_ok)
    fprintf('Max |Dtheta| (feasible): %.4f\n', max(diffs_ok));
    fprintf('Mean |Dtheta| (feasible): %.4f\n', mean(diffs_ok));
end
end

%% -----------------------------------------------------------------------
%% CSV writer
%% -----------------------------------------------------------------------
function write_csv(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 's,theta_ce,theta_hat,abs_diff,ce_feasible\n');
for k = 1:numel(rows)
    r = rows(k);
    fprintf(fid, '%.4f,%.10f,%.10f,%.10f,%d\n', ...
        r.s, r.theta_ce, r.theta_hat, r.abs_diff, r.ce_feasible);
end
end

%% -----------------------------------------------------------------------
%% TEX writer (tabular body only; table wrapper is in the paper source)
%% -----------------------------------------------------------------------
function write_tex(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by theta_equivalence_table.m\n');
fprintf(fid, '\\begin{tabular}{ccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '$s$ & $\\theta^*(s)$ & $\\widehat{\\theta}(s)$ & $|\\Delta\\theta|$ & CE feasible \\\\\n');
fprintf(fid, '\\midrule\n');
for k = 1:numel(rows)
    r = rows(k);
    if r.ce_feasible
        fprintf(fid, '%.3f & %.6f & %.6f & %.6f & Yes \\\\\n', ...
            r.s, r.theta_ce, r.theta_hat, r.abs_diff);
    else
        fprintf(fid, '%.3f & -- & %.6f & -- & No \\\\\n', r.s, r.theta_hat);
    end
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

%% -----------------------------------------------------------------------
%% Empty row struct
%% -----------------------------------------------------------------------
function row = empty_row()
row = struct( ...
    's',           NaN,   ...
    'theta_ce',    NaN,   ...
    'theta_hat',   NaN,   ...
    'abs_diff',    NaN,   ...
    'ce_feasible', false);
end
