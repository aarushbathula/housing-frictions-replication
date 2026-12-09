function res = solve_ce_equilibrium(p)
%SOLVE_CE_EQUILIBRIUM Find the CE BGP: free entry with the matching and pool bounds.
%   Implements the equilibrium definition from Chapter 2 (The Model). Free
%   entry W_S = W_R holds when the searcher inflow iota is interior; when the
%   whole rural pool searches (iota = 1-s) it holds as W_S >= W_R. Matching is
%   M = min{u*m(theta), V}. locate_ce_equilibria returns every equilibrium in
%   all four regimes (interior, pool_corner, rationing, rationing_pool); the
%   highest-s one is selected. Not used in the main calibration path (which
%   fixes s* = 0.85 as a target, an interior equilibrium); used by welfare
%   diagnostics and robustness checks.
%
%   v1 searched the interior regime only, so the selected equilibrium jumped
%   to the low-s root whenever a shock moved the high-s equilibrium into a
%   corner. See CHANGELOG.md.
%
%   Inputs:  p — parameter struct (as required by solve_bgp_for_s).
%   Outputs: res — bgp_state struct at the selected equilibrium (includes
%            free_entry_residual, W_R, W_U, W_S_implied, pi_m), plus regime,
%            all_s_roots, all_regimes, root_selection_rule.
%   Paper exhibit: Chapter 2 (The Model); used by welfare/robustness diagnostics,
%            not the main calibration path.

s_lo = 0.05;
s_hi = 0.98;
eq = locate_ce_equilibria(p, s_lo, s_hi);
if isempty(eq)
    error('solve_ce_equilibrium:no_root', ...
        'No CE equilibrium (interior or corner) found on [%.2f, %.2f].', ...
        s_lo, s_hi);
end

% Multiple equilibria are a documented feature of this class of matching
% model (see diagnostics/diagnostic_equilibrium_uniqueness.m): a
% low-urbanisation trap and the economically selected high-urbanisation
% equilibrium. The highest-s equilibrium is always taken as the CE BGP.
if numel(eq) > 1
    warning('solve_ce_equilibrium:multiple_roots', ...
        ['Found %d equilibria on [%.2f, %.2f]; selecting the ' ...
         'highest-s one, %.10f (%s).'], numel(eq), s_lo, s_hi, eq(end).s, ...
        eq(end).regime);
end

res = eq(end);
res.all_s_roots = [eq.s]';
res.all_regimes = {eq.regime}';
res.root_selection_rule = 'highest_s';
end
