function res = solve_ce_equilibrium(p)
%SOLVE_CE_EQUILIBRIUM Find the CE BGP by solving the free-entry condition W_S = W_R.
%   Implements the equilibrium definition from Chapter 2 (The Model): locates s*
%   such that the searcher value W_S reconstructed from its Bellman equals the
%   rural outside option W_R = 1/(1-beta_s). Not used in the main calibration
%   path (which fixes s* = 0.85 as a target); used by welfare diagnostics and
%   robustness checks.
%
%   Inputs:  p — parameter struct (as required by solve_bgp_for_s).
%   Outputs: res — struct from solve_bgp_for_s at the selected s*, augmented
%            with free_entry_residual, W_R, W_U, W_S_implied, pi_m,
%            all_s_roots, root_selection_rule, root_info.
%   Paper exhibit: Chapter 2 (The Model); used by welfare/robustness diagnostics,
%            not the main calibration path.

s_lo = 0.05;
s_hi = 0.98;
[s_roots, root_info] = locate_free_entry_roots(s_lo, s_hi, p);
if isempty(s_roots)
    error('solve_ce_equilibrium:no_root', ...
        ['No free-entry root found on the feasible subset of [%.2f, %.2f]. ' ...
         'Finite scan points: %d.'], s_lo, s_hi, root_info.n_finite);
end

% Multiple free-entry roots are a documented feature of this class of
% matching model (see diagnostics/diagnostic_equilibrium_uniqueness.m): a
% low-urbanisation trap and the economically selected high-urbanisation
% equilibrium. The highest-s root is always taken as the CE BGP.
if numel(s_roots) > 1
    warning('solve_ce_equilibrium:multiple_roots', ...
        ['Found %d free-entry roots on [%.2f, %.2f]; selecting the ' ...
         'highest-s root %.10f.'], numel(s_roots), s_lo, s_hi, s_roots(end));
end

s_star = s_roots(end);
res = solve_bgp_for_s(s_star, p);

if res.ok
    [resid, diag] = free_entry_residual(s_star, p);
    res.free_entry_residual = resid;
    res.W_R = diag.W_R;
    res.W_U = diag.W_U;
    res.W_S_implied = diag.W_S_implied;
    res.pi_m = diag.pi_m;
    res.all_s_roots = s_roots;
    res.root_selection_rule = 'highest_s';
    res.root_info = root_info;
end
end

% Grid scan for sign changes in the free-entry residual over the full
% feasible range, each refined with a bracketed fzero; returns every
% distinct root found (deduplicated below), not just the first.
function [s_roots, info] = locate_free_entry_roots(s_lo, s_hi, p)
scan_grid = linspace(s_lo, s_hi, 800);
resid_grid = nan(size(scan_grid));

for i = 1:numel(scan_grid)
    resid_grid(i) = free_entry_residual(scan_grid(i), p);
end

finite_mask = isfinite(resid_grid);
finite_idx = find(finite_mask);
s_roots = [];
brackets = zeros(0, 2);

if isempty(finite_idx)
    info = struct( ...
        's_grid', scan_grid, ...
        'resid_grid', resid_grid, ...
        'finite_mask', finite_mask, ...
        'n_finite', 0, ...
        's_brackets', brackets);
    return;
end

opts = optimset('TolX', 1e-10, 'Display', 'off');
for i = 1:(numel(scan_grid) - 1)
    r1 = resid_grid(i);
    r2 = resid_grid(i + 1);
    if ~(isfinite(r1) && isfinite(r2))
        continue;
    end
    if r1 == 0
        s_roots(end + 1, 1) = scan_grid(i); %#ok<AGROW>
        continue;
    end
    if r1 * r2 < 0
        bracket = [scan_grid(i), scan_grid(i + 1)];
        s_root = fzero(@(s) free_entry_residual(s, p), bracket, opts);
        s_roots(end + 1, 1) = s_root; %#ok<AGROW>
        brackets(end + 1, :) = bracket; %#ok<AGROW>
    end
end

if ~isempty(s_roots)
    s_roots = sort(s_roots(:));
    % Drop near-duplicate roots (e.g. an exact zero on the grid plus a
    % bracketed root on the adjacent interval converging to the same point).
    keep = [true; abs(diff(s_roots)) > 1e-8];
    s_roots = s_roots(keep);
end

info = struct( ...
    's_grid', scan_grid, ...
    'resid_grid', resid_grid, ...
    'finite_mask', finite_mask, ...
    'n_finite', numel(finite_idx), ...
    'finite_s_min', scan_grid(finite_idx(1)), ...
    'finite_s_max', scan_grid(finite_idx(end)), ...
    'resid_min', min(resid_grid(finite_idx)), ...
    'resid_max', max(resid_grid(finite_idx)), ...
    's_brackets', brackets);
end

function [resid, diag] = free_entry_residual(s, p)
tmp = solve_bgp_for_s(s, p);

diag = struct( ...
    'W_R', NaN, ...
    'W_U', NaN, ...
    'W_S_implied', NaN, ...
    'pi_m', NaN);

if ~tmp.ok
    resid = NaN;
    return;
end

beta_s = tmp.beta_s;
pi_m = tmp.M / tmp.u;

% Dynare Bellmans in the stationary BGP are
%   W_U = z0*s^psi - r_tilde - phi0*s
%         + beta_s * ((1-lambda_d)*W_U + lambda_d*W_S)
%   W_S = 1 - chi_tilde + beta_s * (pi_m*W_U + (1-pi_m)*W_S).
%
% Free entry requires W_S = W_R = 1/(1-beta_s). Substituting W_S = W_R into
% the urban Bellman gives
%   [1 - beta_s*(1-lambda_d)] * W_U
%     = z0*s^psi - r_tilde - phi0*s + beta_s*lambda_d*W_R,
% so
%   W_U = (z0*s^psi - r_tilde - phi0*s + beta_s*lambda_d*W_R)
%         / [1 - beta_s*(1-lambda_d)].
%
% Evaluating the searcher Bellman at the same free-entry target then gives
%   W_S_implied = 1 - chi_tilde + beta_s*(pi_m*W_U + (1-pi_m)*W_R),
% and the fixed-point residual is W_S_implied - W_R.

W_R = 1 / (1 - beta_s);
u_U_flow = p.z0 * s^p.psi - tmp.r_tilde - p.phi0 * s;
W_U = (u_U_flow + beta_s * p.lambda_d * W_R) ...
    / (1 - beta_s * (1 - p.lambda_d));

u_S_flow = 1 - p.chi_tilde;
W_S_implied = u_S_flow + beta_s * (pi_m * W_U + (1 - pi_m) * W_R);
resid = W_S_implied - W_R;

diag = struct( ...
    'W_R', W_R, ...
    'W_U', W_U, ...
    'W_S_implied', W_S_implied, ...
    'pi_m', pi_m);
end
