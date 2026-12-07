function res = solve_planner_bgp_for_s(s, p)
%SOLVE_PLANNER_BGP_FOR_S Constrained-efficient (planner) BGP for a given urban share s.
%   Implements the planner's inner optimisation over theta at fixed s, as in
%   Chapter 3 (Welfare, sec:welfare_scope) and Appendix A. Maximises
%   V*(s,theta) = Wflow(s,theta)/(1-beta*(1+nu*s^xi)) without imposing Nash
%   bargaining or the private investment FOC (r_tilde and J_V are NaN in output).
%   Shared by make_welfare_outputs and make_welfare_sweeps.
%
%   Inputs:
%     s  — candidate urban share (scalar in (0,1))
%     p  — parameter struct (must contain beta, nu, xi, mu_bar, eta,
%           lambda_d, delta_h, kappa_I_bar, gamma_V_bar, z0, psi,
%           chi_tilde, phi0)
%   Output:
%     res — struct with fields: ok, s, H, V, theta, u, iota, M, q, pi_m,
%            I, r_tilde, J_V, Y, C, W_flow, V_welfare, g, beta_s,
%            mapping_type, theta_boundary_hit, theta_window_low,
%            theta_window_high
%   Paper exhibit: Chapter 3 (sec:welfare_scope); used by welfare outputs/sweeps.

res = struct('ok', false);

if s <= 0.001 || s >= 0.999
    return;
end

beta_s = p.beta * (1 + p.nu * s^p.xi);
if beta_s >= 1.0
    return;
end

% Coarse log-spaced grid to locate the neighbourhood of the global optimum
% (V_welfare need not be unimodal over the full range), then fminbnd refines
% locally within the immediately adjacent grid interval only.
theta_grid = logspace(-2.0, 1.0, 240);
V_grid = nan(size(theta_grid));

for i = 1:numel(theta_grid)
    candidate = planner_bgp_from_theta(s, theta_grid(i), p);
    if candidate.ok
        V_grid(i) = candidate.V_welfare;
    end
end

valid = isfinite(V_grid);
if ~any(valid)
    return;
end

[~, idx_best] = max(V_grid);
seed_theta = theta_grid(idx_best);
lb = theta_grid(max(1, idx_best - 1));
ub = theta_grid(min(numel(theta_grid), idx_best + 1));

if lb < ub
    opts = optimset('TolX', 1e-10, 'Display', 'off');
    [candidate_theta, ~] = fminbnd(@(theta) planner_theta_objective_loss(theta, s, p), ...
        lb, ub, opts);
    candidate = planner_bgp_from_theta(s, candidate_theta, p);
else
    candidate = struct('ok', false);
end

% Falls back to the best grid point if the local refinement failed or did
% not improve on it, so the coarse grid result is always a valid floor.
seed = planner_bgp_from_theta(s, seed_theta, p);
if candidate.ok && candidate.V_welfare >= seed.V_welfare
    res = candidate;
else
    res = seed;
end

tol = 1e-6;
res.theta_boundary_hit = (abs(res.theta - theta_grid(1)) < tol) || ...
    (abs(res.theta - theta_grid(end)) < tol);
res.theta_window_low = lb;
res.theta_window_high = ub;
end

function loss = planner_theta_objective_loss(theta, s, p)
res = planner_bgp_from_theta(s, theta, p);
if ~res.ok
    loss = 1e10;
    return;
end
loss = -res.V_welfare;
end

function res = planner_bgp_from_theta(s, theta, p)
res = struct('ok', false);

if s <= 0.001 || s >= 0.999 || theta <= 0.001 || theta >= 20
    return;
end

beta_s = p.beta * (1 + p.nu * s^p.xi);
if beta_s >= 1.0
    return;
end

M = p.lambda_d * s;
m_th = matching_probability(theta, p);
if m_th <= 0 || m_th >= 1
    return;
end

u_val = M / m_th;
V_val = theta * u_val;
H_val = s + V_val;
I_val = p.delta_h * H_val;
q_val = M / V_val;
iota_val = u_val - M;

if q_val >= 1 - 1e-10
    return;
end

if iota_val < -1e-8 || iota_val > 1 - s + 1e-8
    return;
end

Y = (1 - s) + p.z0 * s^(1 + p.psi);
C = Y - 0.5 * p.kappa_I_bar * I_val^2 - p.gamma_V_bar * V_val;
W_flow = C - p.chi_tilde * u_val - p.phi0 * s^2;
V_welfare = W_flow / (1 - beta_s);

res = struct( ...
    'ok', true, ...
    'mapping_type', 'planner', ...
    's', s, ...
    'H', H_val, ...
    'V', V_val, ...
    'theta', theta, ...
    'u', u_val, ...
    'iota', iota_val, ...
    'M', M, ...
    'q', q_val, ...
    'pi_m', m_th, ...
    'I', I_val, ...
    'r_tilde', NaN, ...
    'J_V', NaN, ...
    'Y', Y, ...
    'C', C, ...
    'W_flow', W_flow, ...
    'V_welfare', V_welfare, ...
    'g', p.nu * s^p.xi, ...
    'beta_s', beta_s);
end
