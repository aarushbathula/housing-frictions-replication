function results = run_dynare_model(cfg)
%RUN_DYNARE_MODEL Stage and solve the decentralised equilibrium model via Dynare.
%   Shared entry point for all scripts requiring the Chapter 2 (The Model)
%   decentralised equilibrium linearised around the BGP. Stages housing_search.mod
%   and its generated include files into interim/, runs Dynare first-order
%   perturbation, and returns oo_ and M_ from the saved results file.
%   Model equations and the full BGP system are documented in Appendix A.
%
%   Inputs:  cfg — struct from params() (calibration + runtime paths).
%   Outputs: results — struct with fields oo_, M_ (Dynare's results workspace),
%            loaded from interim/housing_search/Output/housing_search_results.mat.
%            Also writes staged .mod/.inc files and Dynare's own build output
%            under interim/ as a side effect.
%   Paper exhibit: none directly; called by every runner that needs a Dynare
%            solve (baseline IRFs, IRF robustness, welfare outputs).

dynare_dir = cfg.runtime.dynare_dir;
generated_dir = cfg.runtime.generated_dir;
interim_dir = cfg.runtime.interim_dir;

if ~exist(interim_dir, 'dir')
    mkdir(interim_dir);
end

sync_dynare_params(cfg);
% Clear any +housing_search package / .m files left by a prior solve before
% staging fresh inputs, so Dynare cannot pick up stale generated code.
cleanup_interim(interim_dir);
stage_dynare_inputs(dynare_dir, generated_dir, interim_dir);

original_dir = pwd;
cleanup_obj = onCleanup(@() cd(original_dir)); %#ok<NASGU>
% Dynare resolves the .mod file and its @#include directives relative to the
% current directory, so it must run from interim_dir rather than being
% passed a path.
cd(interim_dir);

% 'noclearall' keeps this function's own workspace (cfg, paths) intact;
% otherwise Dynare's default clear-all would wipe them mid-call.
dynare('housing_search.mod', 'noclearall');

results_path = fullfile(interim_dir, 'housing_search', 'Output', ...
    'housing_search_results.mat');
assert(isfile(results_path), 'Dynare results file not found: %s', results_path);

results = load(results_path, 'oo_', 'M_');
assert(isfield(results, 'oo_') && isfield(results, 'M_'), ...
    'Dynare results file is missing oo_ or M_.');
end

function cleanup_interim(interim_dir)
targets = {'+housing_search', 'housing_search', 'housing_search.log', ...
    'housing_search.m', 'housing_search_static.m', 'housing_search_dynamic.m'};
for i = 1:numel(targets)
    target = fullfile(interim_dir, targets{i});
    if isfolder(target)
        rmdir(target, 's');
    elseif isfile(target)
        delete(target);
    end
end
end

function stage_dynare_inputs(dynare_dir, generated_dir, interim_dir)
copyfile(fullfile(dynare_dir, 'housing_search.mod'), ...
    fullfile(interim_dir, 'housing_search.mod'));
copyfile(fullfile(generated_dir, 'params_generated.inc'), ...
    fullfile(interim_dir, 'params_generated.inc'));
copyfile(fullfile(generated_dir, 'initval_generated.inc'), ...
    fullfile(interim_dir, 'initval_generated.inc'));
end
