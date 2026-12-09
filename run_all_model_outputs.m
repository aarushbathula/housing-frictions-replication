%% run_all_model_outputs.m — Master output runner for the replication package.
%  Run from the repository root. All outputs are written to outputs/.
%
%  Dissertation cross-references:
%    Steps 2–3: Chapter 5 (Quantitative Results) — baseline IRFs (fig:irf_mu,
%               fig:irf_kappa, fig:irf_gammaV) and robustness fans
%               (fig:irf_robustness_xi, fig:irf_robustness_nu, sec:irf_robustness).
%    Steps 4–5: Chapter 3 (Welfare) — CE local diagnostic (eq:Dce), growth wedge
%               (eq:Omega), planner comparison; sensitivity sweeps over xi and nu.
%    Step 6:    Chapter 4 (Calibration) — implied BGP table (tab:params_targets)
%               and calibration sweeps.
%    Step 7:    Appendix C (Additional Results) — robustness tables (matching form,
%               phi, psi).
%    Step 8:    Not reported in the dissertation — model audit checks verifying the
%               unconstrained matching branch and BGP derivative approach.
%    Step 9:    Chapter 5 §5.3 — growth-foregone illustration (fig:growth_foregone).
%    Step 10:   Added in v2 — global comparative statics across equilibrium regimes
%               (outputs/irfs/equilibrium_regimes.pdf). See CHANGELOG.md.
%
%  Inputs:  none (reads calibration from src/config/params.m via each runner).
%  Outputs: all files under outputs/irfs/, outputs/welfare/, outputs/calibration/.
%  Step 3 re-solves the Dynare model at 11 grid points; the calibration and
%  sweep steps are closed-form.

script_dir = fileparts(mfilename('fullpath'));
src_dir = fullfile(script_dir, 'src');
runners_dir = fullfile(src_dir, 'runners');

assert(isfolder(src_dir), 'Missing source directory: %s', src_dir);

original_dir = pwd;
cleanup_obj = onCleanup(@() cd(original_dir)); %#ok<NASGU>

addpath(genpath(src_dir), '-begin');
cd(script_dir);

fprintf('\n=== 1/10 Refresh Dynare include files ===\n');
sync_dynare_params();

fprintf('\n=== 2/10 Baseline IRFs ===\n');
run(fullfile(runners_dir, 'make_baseline_irfs.m'));

fprintf('\n=== 3/10 IRF robustness fans ===\n');
run(fullfile(runners_dir, 'make_irf_robustness.m'));

fprintf('\n=== 4/10 Welfare analysis ===\n');
run(fullfile(runners_dir, 'make_welfare_outputs.m'));

fprintf('\n=== 5/10 Welfare xi/nu sweeps ===\n');
run(fullfile(runners_dir, 'make_welfare_sweeps.m'));

fprintf('\n=== 6/10 Calibration tables ===\n');
run(fullfile(runners_dir, 'make_calibration_tables.m'));

fprintf('\n=== 7/10 Robustness tables ===\n');
run(fullfile(runners_dir, 'make_robustness_tables.m'));

fprintf('\n=== 8/10 Model audit checks ===\n');
run(fullfile(runners_dir, 'make_model_audit_outputs.m'));

fprintf('\n=== 9/10 Growth-foregone illustration figure ===\n');
run(fullfile(runners_dir, 'make_growth_foregone.m'));

fprintf('\n=== 10/10 Equilibrium regimes (global comparative statics, v2) ===\n');
make_equilibrium_regimes();

fprintf('\nAll model outputs were regenerated in %s\n', fullfile(script_dir, 'outputs'));
