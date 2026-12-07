function eps_theta = matching_tightness_elasticity(theta, p)
%MATCHING_TIGHTNESS_ELASTICITY Tightness elasticity epsilon = d log pi / d log theta.
%   Used in the Hosios condition (Chapter 3, eq:hosios, sec:hosios): phi = 1 - epsilon(theta*).
%   Exponential: epsilon = (1-eta)*x / (e^x - 1), x = mu_bar*theta^(1-eta).
%   Cobb-Douglas: epsilon = 1 - eta (constant).
%
%   Inputs:  theta — market tightness. p — parameter struct (mu_bar, eta, matching_form).
%   Outputs: eps_theta — elasticity epsilon(theta).
%   Paper exhibit: Chapter 3 (eq:hosios); used in Hosios-gap diagnostics.

form = canonical_matching_form(p);
x = p.mu_bar * theta^(1 - p.eta);

switch form
    case 'exponential'
        denom = exp(x) - 1;
        if abs(denom) < 1e-12
            % x/(e^x - 1) -> 1 as x -> 0 (L'Hopital), so epsilon -> 1-eta,
            % matching the Cobb-Douglas constant in this limit.
            eps_theta = 1 - p.eta;
        else
            eps_theta = (1 - p.eta) * x / denom;
        end
    case 'cobb_douglas'
        eps_theta = 1 - p.eta;
    otherwise
        error('Unsupported matching form: %s', form);
end
end
