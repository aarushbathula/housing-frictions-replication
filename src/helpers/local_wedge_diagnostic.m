function diag = local_wedge_diagnostic(s_star, p)
%LOCAL_WEDGE_DIAGNOSTIC Compute D(s*_CE) = dWflow/ds + Omega^g at the CE BGP.
%   Implements the headline welfare diagnostic in Chapter 3 (eq:Dce, sec:diagnostic).
%   dWflow/ds is a centred numerical derivative of the CE BGP reconstruction;
%   Omega^g is the growth wedge (eq:Omega).
%
%   Inputs:  s_star — urban share at which to evaluate D (typically the CE BGP s*).
%            p — parameter struct (passed through to solve_bgp_for_s).
%   Outputs: diag — struct with fields ok, dWflow_ds, Omega_g, D_ce, growth_share.
%   Paper exhibit: Chapter 3 (eq:Dce); feeds tab:wedge, tab:sweep, welfare runners.

diag = struct( ...
    'ok', false, ...
    'dWflow_ds', NaN, ...
    'Omega_g', NaN, ...
    'D_ce', NaN, ...
    'growth_share', NaN);

% Centred numerical derivative step. diagnostic_d_step_sensitivity.m checks
% that D(s*_CE) is stable across h in {1e-3, ..., 1e-7}; this value (1e-5) is
% the one used in every reported table.
ds = 1e-5;
s_up = min(0.999, s_star + ds);
s_dn = max(0.001, s_star - ds);

res_up = solve_bgp_for_s(s_up, p);
res_dn = solve_bgp_for_s(s_dn, p);
res_ce = solve_bgp_for_s(s_star, p);

if ~(res_up.ok && res_dn.ok && res_ce.ok)
    return;
end

dWflow_ds = (res_up.W_flow - res_dn.W_flow) / (s_up - s_dn);
Omega_g = growth_wedge(res_ce, p);
D_ce = dWflow_ds + Omega_g;
growth_share = 100 * Omega_g / D_ce;

diag = struct( ...
    'ok', true, ...
    'dWflow_ds', dWflow_ds, ...
    'Omega_g', Omega_g, ...
    'D_ce', D_ce, ...
    'growth_share', growth_share);
end
