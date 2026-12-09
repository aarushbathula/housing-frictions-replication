function theta_bar = matching_cap_threshold(p)
%MATCHING_CAP_THRESHOLD Tightness at which the matching cap M <= V starts to bind.
%   Matches are M = min{u*m(theta), V}, so the fill rate is
%   q = min{m(theta)/theta, 1}. Because m(theta)/theta is decreasing, the cap
%   binds (q = 1, pi = theta) exactly when theta <= theta_bar, where
%   m(theta_bar) = theta_bar.
%     Exponential:  1 - exp(-mu_bar*theta^(1-eta)) = theta  (solved numerically)
%     Cobb-Douglas: mu_bar*theta^(1-eta) = theta  =>  theta_bar = mu_bar^(1/eta)
%
%   Inputs:  p — parameter struct (mu_bar, eta, matching_form).
%   Outputs: theta_bar — cap threshold (0.3018 at the baseline calibration,
%            against theta* = 0.35, i.e. q* = 0.917).
%   Paper exhibit: none directly; used by the BGP and equilibrium solvers.

form = canonical_matching_form(p);
switch form
    case 'exponential'
        f = @(t) matching_probability(t, p) - t;
        % m(t) - t > 0 near zero (m'(0) = Inf) and < 0 at t = 1 (m < 1).
        theta_bar = fzero(f, [1e-12, 1], optimset('TolX', 1e-14, 'Display', 'off'));
    case 'cobb_douglas'
        theta_bar = p.mu_bar^(1 / p.eta);
    otherwise
        error('Unsupported matching form: %s', form);
end
end
