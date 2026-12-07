function form = canonical_matching_form(input)
%CANONICAL_MATCHING_FORM Normalise matching technology label to a canonical string.
%   The baseline matching function is exponential (Chapter 2, The Model):
%   pi(theta) = 1 - exp(-mu*theta^(1-eta)). Cobb-Douglas (pi = mu*theta^(1-eta))
%   is supported for Appendix C robustness tables only; it is never passed to
%   Dynare, which hardcodes the exponential form.
%   INPUT may be a parameter struct with a matching_form field or a string label.
%
%   Inputs:  input (optional) — parameter struct or string label; defaults to
%            'exponential' if omitted or empty.
%   Outputs: form — canonical string, 'exponential' or 'cobb_douglas'.
%   Paper exhibit: none directly; used throughout the matching/BGP helpers.

if nargin < 1 || isempty(input)
    form = 'exponential';
elseif isstruct(input)
    if isfield(input, 'matching_form') && ~isempty(input.matching_form)
        form = lower(strtrim(char(input.matching_form)));
    else
        form = 'exponential';
    end
else
    form = lower(strtrim(char(input)));
end

switch form
    case {'exponential', 'exp'}
        form = 'exponential';
    case {'cobb_douglas', 'cobb-douglas', 'cd'}
        form = 'cobb_douglas';
    otherwise
        error('Unsupported matching form: %s', form);
end
end
