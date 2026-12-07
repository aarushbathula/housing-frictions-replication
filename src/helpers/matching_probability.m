function pi_m = matching_probability(theta, p)
%MATCHING_PROBABILITY Per-searcher match probability pi(theta) (Chapter 2, The Model).
%   Exponential (baseline): pi = 1 - exp(-mu_bar * theta^(1-eta)).
%   Cobb-Douglas (Appendix C robustness only): pi = mu_bar * theta^(1-eta).
%
%   Inputs:  theta — market tightness. p — parameter struct (mu_bar, eta, matching_form).
%   Outputs: pi_m — match probability.
%   Paper exhibit: Chapter 2 (The Model); used throughout BGP/planner solvers.

form = canonical_matching_form(p);
x = p.mu_bar * theta^(1 - p.eta);

switch form
    case 'exponential'
        pi_m = 1 - exp(-x);
    case 'cobb_douglas'
        pi_m = x;
    otherwise
        error('Unsupported matching form: %s', form);
end
end
