function value = growth_wedge(res, p)
%GROWTH_WEDGE Compute Omega^g = beta*nu*xi*s^(xi-1)*Vlife (Chapter 3, eq:Omega).
%   Vlife = Wflow/(1 - beta*(1+nu*s^xi)) is the discounted lifetime welfare at s.
%
%   Inputs:  res — BGP result struct with fields s, V_welfare (e.g. from
%            solve_bgp_for_s or solve_planner_bgp_for_s).
%            p   — parameter struct with fields beta, nu, xi.
%   Outputs: value — Omega^g, the growth wedge term (eq:Omega).
%   Paper exhibit: Chapter 3 (eq:Omega); feeds tab:wedge, tab:sweep.
s_safe = max(res.s, 1e-6); % guards s^(xi-1) at s -> 0, which is never the CE/planner BGP
value = p.beta * p.nu * p.xi * s_safe^(p.xi - 1) * res.V_welfare;
end
