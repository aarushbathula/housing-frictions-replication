function res = solve_bgp_for_s(s, p)
%SOLVE_BGP_FOR_S Reconstruct the CE BGP equilibrium at a given urban share s.
%   Solves the full CE BGP system from Appendix A (Model Details): recovers
%   theta, H, V, u, r_tilde, J_V, and welfare flow Wflow = C - chi*u - phi0*s^2.
%   Called by local_wedge_diagnostic (Chapter 3, eq:Dce) and calibration
%   tables (Chapter 4). Supports both exponential and Cobb-Douglas matching.
%
%   Solve order: theta is the uncapped root of the investment first-order
%   condition (ce_interior_theta); every other quantity is then recovered
%   algebraically from (s, theta) by bgp_state. res.ok is false, with res
%   otherwise containing only the 'ok' field, whenever no uncapped root
%   exists or the implied searcher inflow iota lies outside [0, 1-s] —
%   callers must check res.ok before using res.
%
%   This is the interior (q < 1, 0 <= iota <= 1-s) branch only. Equilibria
%   where the matching cap or the searcher-pool bound binds are found by
%   locate_ce_equilibria / solve_ce_equilibrium.
%
%   Inputs:  s — urban share (scalar in (0,1)). p — parameter struct (must
%            include beta, nu, xi, delta_h, lambda_d, eta, mu_bar, kappa_I_bar,
%            gamma_V_bar, z0, psi, chi_tilde, phi0, phi, delta).
%   Outputs: res — struct with field ok, and (if ok) s, H, V, theta, u, iota,
%            M, q, pi_m, I, r_tilde, J_V, Y, C, W_flow, V_welfare, g, beta_s,
%            plus the fields added by bgp_state.
%   Paper exhibit: Chapter 3 (eq:Dce) and Chapter 4 calibration tables.

res = struct('ok', false);

if s <= 0.001 || s >= 0.999
    return;
end

if ~isfield(p, 'matching_form') || isempty(p.matching_form)
    p.matching_form = 'exponential';
end

[theta, found_root] = ce_interior_theta(s, p);
if ~found_root
    return;
end

st = bgp_state(s, theta, p);
if ~st.ok || st.cap_binds || st.q >= 1 - 1e-10 || ~st.pool_feasible
    return;
end

res = st;
end
