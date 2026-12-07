function mu_bar = invert_matching_efficiency(pi_star, theta_star, eta, matching_form)
%INVERT_MATCHING_EFFICIENCY Recover mu_bar from calibration targets (pi*, theta*).
%   Part of the Chapter 4 calibration inversion (tab:params_targets): solves
%   analytically for mu_bar given the target match probability and tightness.
%   Exponential: mu_bar = -log(1 - pi*) / theta*^(1-eta).
%   Cobb-Douglas: mu_bar = pi* / theta*^(1-eta).
%
%   Inputs:  pi_star, theta_star — target match probability and tightness.
%            eta — matching elasticity. matching_form — 'exponential'/'cobb_douglas'.
%   Outputs: mu_bar — matching efficiency scale parameter.
%   Paper exhibit: Chapter 4 (tab:params_targets).

form = canonical_matching_form(matching_form);

assert(theta_star > 0, 'theta_star must be positive.');
assert(pi_star > 0 && pi_star < 1, ...
    'Target match probability must lie in (0,1); got %.6f.', pi_star);

switch form
    case 'exponential'
        mu_bar = -log(1 - pi_star) / (theta_star^(1 - eta));
    case 'cobb_douglas'
        mu_bar = pi_star / (theta_star^(1 - eta));
    otherwise
        error('Unsupported matching form: %s', form);
end
end
