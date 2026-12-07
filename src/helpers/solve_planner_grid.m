function result = solve_planner_grid(p, s_grid, seed_s, window_radius)
%SOLVE_PLANNER_GRID Locate the constrained-efficient (planner) BGP optimum over s.
%   Implements the planner's BGP problem from Chapter 3 (Welfare, sec:welfare_scope):
%   maximise V*(s,theta) = W(s,theta)/(1 - beta*(1+nu*s^xi)) over s in (0,1).
%   Used by make_welfare_outputs and make_welfare_sweeps. Feasibility conditions
%   are given in Appendix A (Model Details).
%
%   Inputs:  p — parameter struct (as required by solve_planner_bgp_for_s).
%            s_grid — vector of candidate urban shares to scan.
%            seed_s (optional) — s value to centre the local refinement window
%            on, overriding the grid argmax; used to keep sweeps continuous.
%            window_radius (optional) — half-width of the fminbnd search
%            window around the seed (default 0.05).
%   Outputs: result — struct with fields ok, s_sp, sp (best BGP result),
%            info (method/boundary diagnostics), and the full grid/valid
%            arrays (s_grid, V_grid, flow_grid, theta_grid, omega_grid, ...).
%   Paper exhibit: Chapter 3 (sec:welfare_scope); used by welfare outputs/sweeps.

if nargin < 3 || isempty(seed_s)
    seed_s = NaN;
end
if nargin < 4 || isempty(window_radius)
    window_radius = 0.05;
end

n_grid = numel(s_grid);
V_grid = nan(1, n_grid);
flow_grid = nan(1, n_grid);
theta_grid = nan(1, n_grid);
omega_grid = nan(1, n_grid);

for i = 1:n_grid
    res = solve_planner_bgp_for_s(s_grid(i), p);
    if res.ok
        V_grid(i) = res.V_welfare;
        flow_grid(i) = res.W_flow;
        theta_grid(i) = res.theta;
        omega_grid(i) = growth_wedge(res, p);
    end
end

valid = isfinite(V_grid);
if ~any(valid)
    result = empty_result(s_grid, V_grid, flow_grid, theta_grid, omega_grid);
    return;
end

s_valid = s_grid(valid);
V_valid = V_grid(valid);

% A caller-supplied seed_s (e.g. the previous sweep point) is preferred over
% the grid argmax so that a sweep over a parameter traces a continuous s_sp
% path rather than jumping between disconnected local optima on each call.
if ~isnan(seed_s) && seed_s > s_valid(1) && seed_s < s_valid(end)
    seed = seed_s;
else
    [~, idx_best] = max(V_valid);
    seed = s_valid(idx_best);
end

lb = max(s_valid(1), seed - window_radius);
ub = min(s_valid(end), seed + window_radius);

opts = optimset('TolX', 1e-8, 'Display', 'off');
[candidate, ~] = fminbnd(@(s) planner_objective_loss(s, p), lb, ub, opts);
sp = solve_planner_bgp_for_s(candidate, p);

if sp.ok
    method = "fminbnd_argmax";
    s_sp = candidate;
else
    % fminbnd landed on an infeasible s (e.g. window pushed past a
    % feasibility boundary); fall back to the best point already evaluated
    % on the coarse grid instead of returning an unsolved result.
    [~, idx_best] = max(V_valid);
    s_sp = s_valid(idx_best);
    method = "grid_argmax_fallback";
    sp = solve_planner_bgp_for_s(s_sp, p);
end

tol = 1e-5;
info = struct();
info.method = method;
info.objective_window_low = lb;
info.objective_window_high = ub;
info.boundary_hit = (abs(s_sp - s_valid(1)) < tol) || (abs(s_sp - s_valid(end)) < tol);
if sp.ok && isfield(sp, 'theta_boundary_hit')
    info.theta_boundary_hit = sp.theta_boundary_hit;
    info.theta_window_low = sp.theta_window_low;
    info.theta_window_high = sp.theta_window_high;
else
    info.theta_boundary_hit = NaN;
    info.theta_window_low = NaN;
    info.theta_window_high = NaN;
end

result = struct( ...
    'ok', sp.ok, ...
    's_sp', s_sp, ...
    'sp', sp, ...
    'info', info, ...
    's_grid', s_grid, ...
    'V_grid', V_grid, ...
    'flow_grid', flow_grid, ...
    'theta_grid', theta_grid, ...
    'omega_grid', omega_grid, ...
    'valid', valid, ...
    's_valid', s_valid, ...
    'V_valid', V_valid, ...
    'flow_valid', flow_grid(valid), ...
    'theta_valid', theta_grid(valid), ...
    'omega_valid', omega_grid(valid));
end

function loss = planner_objective_loss(s, p)
res = solve_planner_bgp_for_s(s, p);
if ~res.ok
    loss = 1e10;
else
    loss = -res.V_welfare;
end
end

function result = empty_result(s_grid, V_grid, flow_grid, theta_grid, omega_grid)
result = struct( ...
    'ok', false, ...
    's_sp', NaN, ...
    'sp', struct('ok', false), ...
    'info', struct(), ...
    's_grid', s_grid, ...
    'V_grid', V_grid, ...
    'flow_grid', flow_grid, ...
    'theta_grid', theta_grid, ...
    'omega_grid', omega_grid, ...
    'valid', false(size(s_grid)), ...
    's_valid', [], ...
    'V_valid', [], ...
    'flow_valid', [], ...
    'theta_valid', [], ...
    'omega_valid', []);
end
