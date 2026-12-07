%% =========================================================================
%%  make_welfare_sweeps.m — Sensitivity sweeps over xi and nu
%% =========================================================================
%%  Checks the Chapter 3 (Welfare) local diagnostic D(s*_CE)
%%  (eq:Dce, sec:diagnostic) across selected growth-parameter values. Output tables
%%  are reported in Appendix C (Additional Results).
%%
%%  Sweep A: xi in {0.50, 0.60, 0.70, 0.80, 0.90, 1.00} at baseline nu
%%  Sweep B: nu in {0.010, 0.014, 0.018, 0.022, 0.025} at xi = 0.70
%%
%%  For each (xi, nu) pair:
%%    - Recalibrate the CE BGP from fixed targets (Chapter 4, tab:params_targets)
%%    - Compute D(s*_CE) = dWflow/ds + Omega^g (Chapter 3, eq:Dce)
%%    - Report planner benchmark moments as companion columns
%%
%%  Solver strategy: sweep Sweep A from xi=1.00 down to xi=0.50, using
%%  the previous solution as the initial-guess seed for the next step.
%%
%%  Inputs:  none (calibration base from params.m; xi/nu grids are literals below).
%%  Outputs: outputs/welfare/sweep_xi.tex, sweep_nu.tex; console printout.
%%  Paper exhibit: Appendix C (Additional Results); underlies tab:sweep, sec:diagnostic.
%%  No Dynare solve: closed-form BGP reconstructions and planner grid search only.
%% =========================================================================

cfg_base = params();
out_dir = cfg_base.runtime.welfare_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

%% -----------------------------------------------------------------------
%% Sweep A: vary xi
%% -----------------------------------------------------------------------

xi_vals = fliplr([0.50, 0.60, 0.70, 0.80, 0.90, 1.00]);  % high to low
n_xi = numel(xi_vals);

results_A = struct( ...
    'xi',    num2cell(nan(1, n_xi)), ...
    'D_ce',  num2cell(nan(1, n_xi)), ...
    'Omega_g', num2cell(nan(1, n_xi)), ...
    'dWflow_ds', num2cell(nan(1, n_xi)), ...
    'growth_share', num2cell(nan(1, n_xi)), ...
    's_SP',  num2cell(nan(1, n_xi)), ...
    'theta_SP', num2cell(nan(1, n_xi)), ...
    'Delta', num2cell(nan(1, n_xi)));

seed_s = NaN;  % warm-started from previous iteration

for k = 1:n_xi
    xi_k = xi_vals(k);
    [p, s_star_ce] = recalibrate_for_sweep(xi_k, cfg_base.calibration.nu);

    [s_sp, sp, ce_res, ce_local] = solve_sweep_point(p, seed_s, s_star_ce);
    seed_s = s_sp;  % use as warm-start for next step

    results_A(k).xi     = xi_k;
    if ce_res.ok
        results_A(k).D_ce = ce_local.D_ce;
        results_A(k).Omega_g = ce_local.Omega_g;
        results_A(k).dWflow_ds = ce_local.dWflow_ds;
        results_A(k).growth_share = ce_local.growth_share;
    end
    if sp.ok
        results_A(k).s_SP    = sp.s;
        results_A(k).theta_SP = sp.theta;
        delta = 100 * (sp.V_welfare - ce_res.V_welfare) / ce_res.V_welfare;
        results_A(k).Delta   = delta;
    else
        warning('Sweep A: planner failed at xi=%.2f', xi_k);
    end
end

% Re-sort ascending in xi for output
[~, idx] = sort([results_A.xi]);
results_A = results_A(idx);

%% -----------------------------------------------------------------------
%% Sweep B: vary nu at fixed xi = 0.70
%% -----------------------------------------------------------------------

nu_vals = [0.010, 0.014, 0.018, 0.022, 0.025];
n_nu = numel(nu_vals);

results_B = struct( ...
    'nu',    num2cell(nan(1, n_nu)), ...
    'D_ce',  num2cell(nan(1, n_nu)), ...
    'Omega_g', num2cell(nan(1, n_nu)), ...
    'dWflow_ds', num2cell(nan(1, n_nu)), ...
    'growth_share', num2cell(nan(1, n_nu)), ...
    's_SP',  num2cell(nan(1, n_nu)), ...
    'theta_SP', num2cell(nan(1, n_nu)), ...
    'Delta', num2cell(nan(1, n_nu)));

seed_s = NaN;

for k = 1:n_nu
    nu_k = nu_vals(k);
    [p, s_star_ce] = recalibrate_for_sweep(0.70, nu_k);

    [s_sp, sp, ce_res, ce_local] = solve_sweep_point(p, seed_s, s_star_ce);
    seed_s = s_sp;

    results_B(k).nu     = nu_k;
    if ce_res.ok
        results_B(k).D_ce = ce_local.D_ce;
        results_B(k).Omega_g = ce_local.Omega_g;
        results_B(k).dWflow_ds = ce_local.dWflow_ds;
        results_B(k).growth_share = ce_local.growth_share;
    end
    if sp.ok
        results_B(k).s_SP    = sp.s;
        results_B(k).theta_SP = sp.theta;
        delta = 100 * (sp.V_welfare - ce_res.V_welfare) / ce_res.V_welfare;
        results_B(k).Delta   = delta;
    else
        warning('Sweep B: planner failed at nu=%.3f', nu_k);
    end
end

%% -----------------------------------------------------------------------
%% Write tables
%% -----------------------------------------------------------------------

write_sweep_A_table(fullfile(out_dir, 'sweep_xi.tex'), results_A);
write_sweep_B_table(fullfile(out_dir, 'sweep_nu.tex'), results_B);
print_sweep_A(results_A);
print_sweep_B(results_B);

fprintf('Sweep outputs written to %s\n', out_dir);


%% -----------------------------------------------------------------------
%% Helper: recalibrate for one (xi, nu) pair
%% -----------------------------------------------------------------------
function [p, s_star_ce] = recalibrate_for_sweep(xi_val, nu_val)
calibrated = calibrate_bgp_targets(struct('xi', xi_val, 'nu', nu_val));
p = calibrated.calibration;
s_star_ce = calibrated.targets.s_star;
end

%% -----------------------------------------------------------------------
%% Helper: solve planner for a given p, optionally warm-starting at seed_s
%% -----------------------------------------------------------------------
function [s_sp, sp, ce_res, ce_local] = solve_sweep_point(p, seed_s, s_ce)
planner_grid = solve_planner_grid(p, linspace(0.50, 0.99, 400), seed_s, 0.08);
if ~planner_grid.ok
    s_sp = NaN;
    sp = struct('ok', false);
    ce_res = struct('ok', false, 'V_welfare', NaN);
    ce_local = empty_local_diag();
    return;
end

s_sp = planner_grid.s_sp;
sp = planner_grid.sp;

% CE welfare: use CE s* from calibration targets (fixed)
ce_res = solve_bgp_for_s(s_ce, p);
ce_local = local_wedge_diagnostic(s_ce, p);
if ~(ce_res.ok && ce_local.ok)
    ce_local = empty_local_diag();
end
end

function diag = empty_local_diag()
diag = struct( ...
    'dWflow_ds', NaN, ...
    'Omega_g', NaN, ...
    'D_ce', NaN, ...
    'growth_share', NaN);
end

%% -----------------------------------------------------------------------
%% Output helpers
%% -----------------------------------------------------------------------

function print_sweep_A(R)
cfg_local = params();
fprintf('\nSweep A — vary xi (nu = %.5f)\n', cfg_local.calibration.nu);
fprintf('%-6s %-11s %-11s %-11s %-11s %-8s %-8s %-8s\n', ...
    'xi', 'D_CE', 'Omega_g', 'dW/ds', 'g_share%', 's*_SP', 'th*_SP', 'Delta%');
for k = 1:numel(R)
    fprintf('%-6.2f %-11.4f %-11.4f %-11.4f %-11.4f %-8.4f %-8.4f %-8.4f\n', ...
        R(k).xi, R(k).D_ce, R(k).Omega_g, R(k).dWflow_ds, ...
        R(k).growth_share, R(k).s_SP, R(k).theta_SP, R(k).Delta);
end
end

function print_sweep_B(R)
fprintf('\nSweep B — vary nu (xi = 0.70)\n');
fprintf('%-6s %-11s %-11s %-11s %-11s %-8s %-8s %-8s\n', ...
    'nu', 'D_CE', 'Omega_g', 'dW/ds', 'g_share%', 's*_SP', 'th*_SP', 'Delta%');
for k = 1:numel(R)
    fprintf('%-6.3f %-11.4f %-11.4f %-11.4f %-11.4f %-8.4f %-8.4f %-8.4f\n', ...
        R(k).nu, R(k).D_ce, R(k).Omega_g, R(k).dWflow_ds, ...
        R(k).growth_share, R(k).s_SP, R(k).theta_SP, R(k).Delta);
end
end

function write_sweep_A_table(path, R)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by make_welfare_sweeps.m\n');
fprintf(fid, '\\begin{tabular}{cccccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '$\\xi$ & $D(s^*_{CE})$ & $\\Omega^g$ & $d\\tilde{\\mathcal{W}}^*/ds$ & Growth share (\\%%) & $s^*_{SP}$ & $\\theta^*_{SP}$ & $\\Delta$ (\\%%) \\\\\n');
fprintf(fid, '\\midrule\n');
for k = 1:numel(R)
    fprintf(fid, '%.2f & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f \\\\\n', ...
        R(k).xi, R(k).D_ce, R(k).Omega_g, R(k).dWflow_ds, ...
        R(k).growth_share, R(k).s_SP, R(k).theta_SP, R(k).Delta);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function write_sweep_B_table(path, R)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by make_welfare_sweeps.m\n');
fprintf(fid, '\\begin{tabular}{cccccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '$\\nu$ & $D(s^*_{CE})$ & $\\Omega^g$ & $d\\tilde{\\mathcal{W}}^*/ds$ & Growth share (\\%%) & $s^*_{SP}$ & $\\theta^*_{SP}$ & $\\Delta$ (\\%%) \\\\\n');
fprintf(fid, '\\midrule\n');
for k = 1:numel(R)
    fprintf(fid, '%.3f & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f \\\\\n', ...
        R(k).nu, R(k).D_ce, R(k).Omega_g, R(k).dWflow_ds, ...
        R(k).growth_share, R(k).s_SP, R(k).theta_SP, R(k).Delta);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end
