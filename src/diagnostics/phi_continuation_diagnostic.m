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

% Probe the uncapped FOC path at s_probe; the pool bound is not imposed,
% so the probe reports W_S - W_R even where iota > 1-s.
[theta, found] = ce_interior_theta(probe.s, p);
if ~found
    return;
end
st = bgp_state(probe.s, theta, p);
if ~st.ok
    return;
end
out.ok = true;
out.theta = st.theta;
out.free_entry_residual = st.free_entry_residual;
out.WS_minus_WR = st.free_entry_residual;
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
% All equilibria in every regime (interior and corners); see
% locate_ce_equilibria. v1 used a private copy of the interior-only solver.
eq = locate_ce_equilibria(p, 0.05, 0.98, 800);
if isempty(eq)
    roots = [];
    regimes = {};
else
    roots = [eq.s]';
    regimes = {eq.regime}';
end
root_info = struct('roots', roots);
root_info.regimes = regimes;
end
