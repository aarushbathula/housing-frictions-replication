%% =========================================================================
%%  diagnostic_d_step_sensitivity.m — Numerical stability of D(s*_CE)
%% =========================================================================
%%  Not part of the canonical replication run. Not reported in the dissertation.
%%  Verifies that the headline welfare diagnostic D(s*_CE) = dWflow/ds + Omega^g
%%  (Chapter 3, eq:Dce) is numerically stable across centred-difference step
%%  sizes h. The canonical implementation uses h = 1e-5 (local_wedge_diagnostic).
%%
%%  A stable D across several orders of magnitude of h confirms the result is
%%  not an artefact of the step choice.
%%
%%  Inputs: none. Outputs: none returned; prints a table to the console.
%%  Paper exhibit: none; supporting robustness check for eq:Dce.
%% =========================================================================

cfg    = params();
p      = cfg.calibration;
s_star = cfg.targets.s_star;

% Omega^g does not depend on h — evaluate once at s*
ce_ref = solve_bgp_for_s(s_star, p);
assert(ce_ref.ok, 'CE reconstruction failed at s* = %.8f.', s_star);
Omega_g = growth_wedge(ce_ref, p);

h_vals = [1e-3, 5e-4, 1e-4, 5e-5, 1e-5, 5e-6, 1e-6, 1e-7];
D_vals = nan(size(h_vals));

fprintf('\nD(s*_CE) STEP-SIZE SENSITIVITY\n');
fprintf('%-10s  %-14s  %-14s  %-14s\n', 'h', 'dWflow/ds', 'Omega^g', 'D(s*_CE)');
fprintf('%s\n', repmat('-', 1, 56));

for k = 1:numel(h_vals)
    h    = h_vals(k);
    s_up = min(0.999, s_star + h);
    s_dn = max(0.001, s_star - h);

    res_up = solve_bgp_for_s(s_up, p);
    res_dn = solve_bgp_for_s(s_dn, p);

    if res_up.ok && res_dn.ok
        dWflow_ds = (res_up.W_flow - res_dn.W_flow) / (s_up - s_dn);
        D_vals(k) = dWflow_ds + Omega_g;
        fprintf('%-10.1e  %-14.6f  %-14.6f  %-14.6f\n', ...
            h, dWflow_ds, Omega_g, D_vals(k));
    else
        fprintf('%-10.1e  %-14s  %-14.6f  %-14s\n', h, 'FAILED', Omega_g, 'FAILED');
    end
end

fprintf('%s\n', repmat('-', 1, 56));

finite_D = D_vals(isfinite(D_vals));
if numel(finite_D) > 1
    fprintf('Range of D across step sizes: [%.6f, %.6f]\n', min(finite_D), max(finite_D));
    fprintf('Max variation (abs):          %.2e\n', max(finite_D) - min(finite_D));
end

canonical_D = D_vals(h_vals == 1e-5);
if isfinite(canonical_D)
    fprintf('Canonical result (h=1e-5):    D = %.6f\n\n', canonical_D);
end
