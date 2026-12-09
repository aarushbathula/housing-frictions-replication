function st = bgp_state(s, theta, p)
%BGP_STATE CE BGP objects at a given urban share s and tightness theta.
%   Single evaluator for the decentralised BGP block (Appendix A), with the
%   matching cap of Chapter 2 imposed explicitly:
%       M = min{u*m(theta), V}   =>   pi = min{m(theta), theta},
%                                     q  = min{m(theta)/theta, 1}.
%   Stationarity fixes M = lambda_d*s, so u = M/pi and V = theta*u. When the
%   cap binds (theta <= theta_bar) every vacancy fills, V = M, and the
%   landlord and investment blocks no longer depend on theta.
%
%   Nothing is solved here: st.foc_residual (investment FOC
%   kappa_I_bar*I - beta_s*J_V) and st.free_entry_residual (W_S - W_R, with
%   W_S evaluated from its Bellman at W_S = W_R) are reported so that callers
%   can impose whichever conditions define the regime they are solving.
%
%   Inputs:  s — urban share in (0,1). theta — tightness > 0. p — parameter struct.
%   Outputs: st — struct with ok (finite, J_V > 0), cap_binds, pool_feasible
%            (0 <= iota <= 1-s), the BGP objects returned by solve_bgp_for_s,
%            and the two residuals.
%   Paper exhibit: none directly; used by solve_bgp_for_s and
%            locate_ce_equilibria.

st = struct('ok', false);

if ~(s > 0.001 && s < 0.999 && theta > 0 && isfinite(theta))
    return;
end

beta_s = p.beta * (1 + p.nu * s^p.xi);
if beta_s >= 1.0
    return;
end
rho = beta_s * (1 - p.delta_h);

M = p.lambda_d * s;
m_th = matching_probability(theta, p);
pi_m = min(m_th, theta);
if ~(pi_m > 0 && pi_m < 1)
    return;
end
cap_binds = m_th >= theta;

u_val = M / pi_m;
V_val = theta * u_val;
q_val = min(M / V_val, 1);
H_val = s + V_val;
I_val = p.delta_h * H_val;
iota_val = u_val - M;

[J_V, r_tilde, linear_ok] = landlord_system(q_val, s, p, beta_s, rho);
if ~linear_ok
    return;
end

W_R = 1 / (1 - beta_s);
W_U = (p.z0 * s^p.psi - r_tilde - p.phi0 * s + beta_s * p.lambda_d * W_R) ...
    / (1 - beta_s * (1 - p.lambda_d));
W_S_implied = (1 - p.chi_tilde) + beta_s * (pi_m * W_U + (1 - pi_m) * W_R);

Y = (1 - s) + p.z0 * s^(1 + p.psi);
C = Y - 0.5 * p.kappa_I_bar * I_val^2 - p.gamma_V_bar * V_val;
W_flow = C - p.chi_tilde * u_val - p.phi0 * s^2;

st = struct( ...
    'ok', true, ...
    'mapping_type', 'ce', ...
    'cap_binds', cap_binds, ...
    'pool_feasible', iota_val >= -1e-8 && iota_val <= 1 - s + 1e-8, ...
    's', s, ...
    'H', H_val, ...
    'V', V_val, ...
    'theta', theta, ...
    'u', u_val, ...
    'iota', iota_val, ...
    'M', M, ...
    'q', q_val, ...
    'pi_m', pi_m, ...
    'I', I_val, ...
    'r_tilde', r_tilde, ...
    'J_V', J_V, ...
    'Y', Y, ...
    'C', C, ...
    'W_flow', W_flow, ...
    'V_welfare', W_flow / (1 - beta_s), ...
    'g', p.nu * s^p.xi, ...
    'beta_s', beta_s, ...
    'W_R', W_R, ...
    'W_U', W_U, ...
    'W_S_implied', W_S_implied, ...
    'foc_residual', p.kappa_I_bar * I_val - beta_s * J_V, ...
    'free_entry_residual', W_S_implied - W_R);
end

% Landlord block, unchanged from the v1 solve_bgp_for_s: (J_F, J_V) solve a
% 2x2 linear system that is affine in the rent wedge r_tilde; W_U is affine
% in r_tilde via the urban Bellman at W_S = W_R; Nash bargaining
% (1-phi)*(W_U - W_S) = phi*(J_F - J_V) then pins down r_tilde.
function [J_V, r_tilde, ok] = landlord_system(q_val, s, p, beta_s, rho)
J_V = NaN;
r_tilde = NaN;
ok = false;

W_R = 1 / (1 - beta_s);
W_S = W_R;

a = 1 - rho * (1 - p.delta);
b = rho * p.delta;
c = 1 - rho * (1 - q_val);
d = rho * q_val;
denom_J = a * c - d * b;
if abs(denom_J) < 1e-12
    return;
end

alpha_V = -p.gamma_V_bar * a / denom_J;
beta_V = d / denom_J;
alpha_F = b * alpha_V / a;
beta_F = (1 + b * beta_V) / a;

e = 1 - beta_s * (1 - p.lambda_d);
w_urban = p.z0 * s^p.psi;
alpha_U = (w_urban - p.phi0 * s + beta_s * p.lambda_d * W_S) / e;
beta_U = -1 / e;

lhs_const = p.phi * (alpha_F - alpha_V);
lhs_r = p.phi * (beta_F - beta_V);
rhs_const = (1 - p.phi) * (alpha_U - W_S);
rhs_r = (1 - p.phi) * beta_U;
denom_r = lhs_r - rhs_r;
if abs(denom_r) < 1e-12
    return;
end

r_tilde = (rhs_const - lhs_const) / denom_r;
J_V = alpha_V + beta_V * r_tilde;
ok = isfinite(J_V) && isfinite(r_tilde) && J_V > 0;
end
