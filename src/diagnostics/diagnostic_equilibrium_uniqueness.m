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
%%  parameter space, not calibrated robustness. Note: perturbing z0 or
%%  kappa_I_bar alone can make the interior BGP branch infeasible; only
%%  preference/friction parameters (phi, gamma_V, chi_tilde) are varied here.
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
    'chi_tilde = 0.040',       override(p_base, 'chi_tilde',    0.040)};

fprintf('\nEQUILIBRIUM UNIQUENESS DIAGNOSTIC  (s in [%.2f, %.2f])\n', s_lo, s_hi);
fprintf('%-28s  %-7s  %s\n', 'Case', 'Roots', 'Root location(s)');
fprintf('%s\n', repmat('-', 1, 62));

for k = 1:size(cases, 1)
    label = cases{k, 1};
    p_k   = cases{k, 2};

    [n_roots, root_locs] = scan_free_entry_roots(p_k, s_lo, s_hi);

    if isempty(root_locs)
        loc_str = 'none';
    else
        loc_str = strjoin(arrayfun(@(x) sprintf('%.4f', x), root_locs, ...
            'UniformOutput', false), ', ');
    end
    fprintf('%-28s  %-7d  %s\n', label, n_roots, loc_str);
end
fprintf('%s\n\n', repmat('-', 1, 62));


%% =========================================================================
%% Helpers
%% =========================================================================

function [n_roots, roots] = scan_free_entry_roots(p, s_lo, s_hi)
scan_grid = linspace(s_lo, s_hi, 600);
resid     = nan(size(scan_grid));

for i = 1:numel(scan_grid)
    resid(i) = free_entry_residual(scan_grid(i), p);
end

opts  = optimset('TolX', 1e-10, 'Display', 'off');
roots = [];

for i = 1:(numel(scan_grid) - 1)
    r1 = resid(i);
    r2 = resid(i + 1);
    if ~(isfinite(r1) && isfinite(r2)), continue; end
    if r1 == 0
        roots(end + 1) = scan_grid(i); %#ok<AGROW>
    elseif r1 * r2 < 0
        rt = fzero(@(s) free_entry_residual(s, p), ...
            [scan_grid(i), scan_grid(i + 1)], opts);
        if isfinite(rt)
            roots(end + 1) = rt; %#ok<AGROW>
        end
    end
end

if ~isempty(roots)
    roots = sort(roots(:));
    roots = roots([true; diff(roots) > 1e-6]);
end
n_roots = numel(roots);
end


function resid = free_entry_residual(s, p)
%FREE_ENTRY_RESIDUAL W_S(s) - W_R(s) along the CE BGP reconstruction.
tmp = solve_bgp_for_s(s, p);
if ~tmp.ok
    resid = NaN;
    return;
end
beta_s = tmp.beta_s;
W_R    = 1 / (1 - beta_s);
pi_m_i = tmp.M / tmp.u;
W_U_i  = (p.z0 * s^p.psi - tmp.r_tilde - p.phi0 * s ...
          + beta_s * p.lambda_d * W_R) ...
         / (1 - beta_s * (1 - p.lambda_d));
W_S_i  = (1 - p.chi_tilde) + beta_s * (pi_m_i * W_U_i + (1 - pi_m_i) * W_R);
resid  = W_S_i - W_R;
end


function p_new = override(p, field, val)
p_new         = p;
p_new.(field) = val;
end
