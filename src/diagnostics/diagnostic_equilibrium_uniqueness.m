%% =========================================================================
%%  diagnostic_equilibrium_uniqueness.m — Free-entry equilibrium root scan
%% =========================================================================
%%  Not part of the canonical replication run. Not reported in the dissertation.
%%  Scans the free-entry residual W_S(s) - W_R(s) over s in [0.05, 0.98] and
%%  maps the full set of equilibrium roots at baseline and under parameter
%%  perturbations.
%%
%%  At the baseline calibration two roots are expected: a low-urbanisation
%%  trap near s ~ 0.10 and the calibrated high-urbanisation equilibrium at
%%  s* = 0.85. Multiple equilibria are a standard feature of search-and-
%%  matching models with strategic complementarities in match formation;
%%  the high-s root is the economically selected equilibrium used throughout
%%  the paper (Chapter 5, sec:bgp_welfare).
%%
%%  Parameters are perturbed directly without recalibration (mu_bar, kappa_I_bar,
%%  z0 held fixed) so this maps the equilibrium structure across the friction-
%%  parameter space, not calibrated robustness. v2: roots in every regime
%%  are reported (interior, pool_corner, rationing, rationing_pool; see
%%  locate_ce_equilibria). v1 scanned the interior regime only, which is why
%%  perturbing kappa_I_bar or mu_bar appeared to make the high-s branch
%%  "infeasible"; those cases are now included.
%%
%%  Inputs: none. Outputs: none returned; prints a table to the console.
%%  Paper exhibit: none; supports the multiplicity discussion referenced from
%%           solve_ce_equilibrium.m's root-selection rule.
%% =========================================================================

cfg_base = params();
p_base   = cfg_base.calibration;
s_lo     = 0.05;
s_hi     = 0.98;

cases = { ...
    'Baseline',                p_base; ...
    'phi = 0.40',              override(p_base, 'phi',          0.40); ...
    'phi = 0.60',              override(p_base, 'phi',          0.60); ...
    'phi = 0.70',              override(p_base, 'phi',          0.70); ...
    'gamma_V = 0.005',         override(p_base, 'gamma_V_bar',  0.005); ...
    'gamma_V = 0.015',         override(p_base, 'gamma_V_bar',  0.015); ...
    'gamma_V = 0.020',         override(p_base, 'gamma_V_bar',  0.020); ...
    'chi_tilde = 0.010',       override(p_base, 'chi_tilde',    0.010); ...
    'chi_tilde = 0.030',       override(p_base, 'chi_tilde',    0.030); ...
    'chi_tilde = 0.040',       override(p_base, 'chi_tilde',    0.040); ...
    'kappa_I x 0.50',          override(p_base, 'kappa_I_bar',  0.50 * p_base.kappa_I_bar); ...
    'kappa_I x 0.90',          override(p_base, 'kappa_I_bar',  0.90 * p_base.kappa_I_bar); ...
    'kappa_I x 1.50',          override(p_base, 'kappa_I_bar',  1.50 * p_base.kappa_I_bar); ...
    'mu x 0.90',               override(p_base, 'mu_bar',       0.90 * p_base.mu_bar); ...
    'mu x 1.50',               override(p_base, 'mu_bar',       1.50 * p_base.mu_bar)};

fprintf('\nEQUILIBRIUM UNIQUENESS DIAGNOSTIC  (s in [%.2f, %.2f])\n', s_lo, s_hi);
fprintf('%-28s  %-7s  %s\n', 'Case', 'Roots', 'Root location(s)');
fprintf('%s\n', repmat('-', 1, 78));

for k = 1:size(cases, 1)
    label = cases{k, 1};
    p_k   = cases{k, 2};

    eq = locate_ce_equilibria(p_k, s_lo, s_hi, 600);
    n_roots = numel(eq);

    if isempty(eq)
        loc_str = 'none';
    else
        loc_str = strjoin(arrayfun(@(e) sprintf('%.4f (%s)', e.s, e.regime), ...
            eq, 'UniformOutput', false), ', ');
    end
    fprintf('%-28s  %-7d  %s\n', label, n_roots, loc_str);
end
fprintf('%s\n\n', repmat('-', 1, 78));


%% =========================================================================
%% Helpers
%% =========================================================================

function p_new = override(p, field, val)
p_new         = p;
p_new.(field) = val;
end
