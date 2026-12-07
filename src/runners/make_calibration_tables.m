%% =========================================================================
%%  make_calibration_tables.m — Chapter 4 calibration tables
%% =========================================================================
%%  Generates the implied BGP table and calibration sweep tables for
%%  Chapter 4 (Calibration) and Appendix C (Additional Results).
%%
%%  Outputs (to outputs/calibration/):
%%    implied_bgp.csv / .tex              — implied BGP moments at baseline;
%%                                          supports tab:params_targets (Chapter 4)
%%    sweep_xi_calibration.csv / .tex     — internally calibrated params across xi
%%    sweep_aux_calibration.csv / .tex    — sensitivity to gamma_V, chi, phi0
%%
%%  All sweeps hold calibration targets (s* = 0.85, V*/H* = 0.07, theta* = 0.35)
%%  fixed and re-run the closed-form inversion in calibrate_bgp_targets.m.
%%
%%  Inputs:  none (calibration from params.m; sweep grids are literals below).
%%  Outputs: outputs/calibration/implied_bgp.{csv,tex},
%%           sweep_xi_calibration.{csv,tex}, sweep_aux_calibration.{csv,tex}.
%%  Paper exhibit: Chapter 4 (tab:params_targets); Appendix C (Additional Results).
%% =========================================================================

cfg = params();
out_dir = cfg.runtime.calibration_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

baseline = calibrate_bgp_targets();
baseline_row = build_implied_bgp_row(baseline);

xi_vals = [0.50, 0.60, 0.70, 0.80, 0.90, 1.00];
gamma_vals = [0.005, 0.010, 0.015, 0.020];
chi_vals = [0.010, 0.020, 0.030, 0.040];
phi0_vals = [0.050, 0.100, 0.150, 0.200];

xi_rows = repmat(empty_xi_row(), numel(xi_vals), 1);
for k = 1:numel(xi_vals)
    c = calibrate_bgp_targets(struct('xi', xi_vals(k)));
    xi_rows(k) = build_xi_row(c);
end

aux_rows = repmat(empty_aux_row(), numel(gamma_vals) + numel(chi_vals) + numel(phi0_vals), 1);
row_idx = 1;

for k = 1:numel(gamma_vals)
    c = calibrate_bgp_targets(struct('gamma_V_bar', gamma_vals(k)));
    aux_rows(row_idx) = build_aux_row('gamma_V_bar', gamma_vals(k), c);
    row_idx = row_idx + 1;
end

for k = 1:numel(chi_vals)
    c = calibrate_bgp_targets(struct('chi_tilde', chi_vals(k)));
    aux_rows(row_idx) = build_aux_row('chi_tilde', chi_vals(k), c);
    row_idx = row_idx + 1;
end

for k = 1:numel(phi0_vals)
    c = calibrate_bgp_targets(struct('phi0', phi0_vals(k)));
    aux_rows(row_idx) = build_aux_row('phi0', phi0_vals(k), c);
    row_idx = row_idx + 1;
end

write_implied_bgp_csv(fullfile(out_dir, 'implied_bgp.csv'), baseline_row);
write_implied_bgp_tex(fullfile(out_dir, 'implied_bgp.tex'), baseline_row);
write_xi_csv(fullfile(out_dir, 'sweep_xi_calibration.csv'), xi_rows);
write_xi_tex(fullfile(out_dir, 'sweep_xi_calibration.tex'), xi_rows);
write_aux_csv(fullfile(out_dir, 'sweep_aux_calibration.csv'), aux_rows);
write_aux_tex(fullfile(out_dir, 'sweep_aux_calibration.tex'), aux_rows);

print_baseline(baseline_row);
print_xi(xi_rows);
print_aux(aux_rows);

fprintf('Calibration sweep outputs written to %s\n', out_dir);


function row = build_implied_bgp_row(c)
bgp = c.bgp;
d = c.diagnostics;
p = c.calibration;
row = struct( ...
    'lambda_d', p.lambda_d, ...
    'H', bgp.H, ...
    'V', bgp.V, ...
    'u', bgp.u, ...
    'M', bgp.M, ...
    'pi_m', bgp.pi_m, ...
    'q', bgp.q, ...
    'iota', bgp.iota, ...
    'I', bgp.I, ...
    'g_pct', 100 * bgp.g, ...
    'beta_g', bgp.beta_g, ...
    'mu_bar', p.mu_bar, ...
    'z0', p.z0, ...
    'kappa_I_bar', p.kappa_I_bar, ...
    'hosios_epsilon', d.hosios_epsilon, ...
    'hosios_gap', d.hosios_gap);
end

function row = build_xi_row(c)
row = struct( ...
    'xi', c.calibration.xi, ...
    'nu', c.calibration.nu, ...
    'g_pct', 100 * c.bgp.g, ...
    'mu_bar', c.calibration.mu_bar, ...
    'z0', c.calibration.z0, ...
    'kappa_I_bar', c.calibration.kappa_I_bar, ...
    'beta_g', c.bgp.beta_g);
end

function row = build_aux_row(param_name, param_value, c)
row = struct( ...
    'param_name', string(param_name), ...
    'param_value', param_value, ...
    'mu_bar', c.calibration.mu_bar, ...
    'z0', c.calibration.z0, ...
    'kappa_I_bar', c.calibration.kappa_I_bar, ...
    'g_pct', 100 * c.bgp.g, ...
    'pi_m', c.bgp.pi_m, ...
    'q', c.bgp.q, ...
    'iota', c.bgp.iota);
end

function row = empty_xi_row()
row = struct( ...
    'xi', NaN, ...
    'nu', NaN, ...
    'g_pct', NaN, ...
    'mu_bar', NaN, ...
    'z0', NaN, ...
    'kappa_I_bar', NaN, ...
    'beta_g', NaN);
end

function row = empty_aux_row()
row = struct( ...
    'param_name', "", ...
    'param_value', NaN, ...
    'mu_bar', NaN, ...
    'z0', NaN, ...
    'kappa_I_bar', NaN, ...
    'g_pct', NaN, ...
    'pi_m', NaN, ...
    'q', NaN, ...
    'iota', NaN);
end

function print_baseline(r)
fprintf('\nBaseline implied BGP quantities\n');
fprintf('%-16s %-10.4f\n', 'lambda', r.lambda_d);
fprintf('%-16s %-10.4f\n', 'H*', r.H);
fprintf('%-16s %-10.4f\n', 'V*', r.V);
fprintf('%-16s %-10.4f\n', 'u*', r.u);
fprintf('%-16s %-10.4f\n', 'M*', r.M);
fprintf('%-16s %-10.4f\n', 'pi*', r.pi_m);
fprintf('%-16s %-10.4f\n', 'q*', r.q);
fprintf('%-16s %-10.4f\n', 'iota*', r.iota);
fprintf('%-16s %-10.4f\n', 'I*', r.I);
fprintf('%-16s %-10.4f\n', 'g* (pct)', r.g_pct);
fprintf('%-16s %-10.4f\n', 'mu_bar', r.mu_bar);
fprintf('%-16s %-10.4f\n', 'z0', r.z0);
fprintf('%-16s %-10.4f\n', 'kappa_I_bar', r.kappa_I_bar);
fprintf('%-16s %-10.4f\n', 'eps(theta*)', r.hosios_epsilon);
fprintf('%-16s %-10.4f\n', 'Hosios gap', r.hosios_gap);
end

function print_xi(rows)
fprintf('\nCalibration sweep A — vary xi at baseline nu\n');
fprintf('%-6s %-10s %-10s %-10s %-12s %-10s\n', ...
    'xi', 'g_pct', 'mu_bar', 'z0', 'kappa_I', 'beta_g');
for k = 1:numel(rows)
    fprintf('%-6.2f %-10.4f %-10.4f %-10.4f %-12.4f %-10.4f\n', ...
        rows(k).xi, rows(k).g_pct, rows(k).mu_bar, rows(k).z0, ...
        rows(k).kappa_I_bar, rows(k).beta_g);
end
end

function print_aux(rows)
fprintf('\nCalibration sweep B — vary auxiliary parameters one at a time\n');
fprintf('%-14s %-10s %-10s %-10s %-12s %-10s %-10s %-10s\n', ...
    'parameter', 'value', 'mu_bar', 'z0', 'kappa_I', 'g_pct', 'pi*', 'q*');
for k = 1:numel(rows)
    fprintf('%-14s %-10.4f %-10.4f %-10.4f %-12.4f %-10.4f %-10.4f %-10.4f\n', ...
        char(rows(k).param_name), rows(k).param_value, rows(k).mu_bar, rows(k).z0, ...
        rows(k).kappa_I_bar, rows(k).g_pct, rows(k).pi_m, rows(k).q);
end
end

function write_implied_bgp_csv(path, r)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'object,value\n');
fprintf(fid, 'lambda_d,%.10f\n', r.lambda_d);
fprintf(fid, 'H,%.10f\n', r.H);
fprintf(fid, 'V,%.10f\n', r.V);
fprintf(fid, 'u,%.10f\n', r.u);
fprintf(fid, 'M,%.10f\n', r.M);
fprintf(fid, 'pi_m,%.10f\n', r.pi_m);
fprintf(fid, 'q,%.10f\n', r.q);
fprintf(fid, 'iota,%.10f\n', r.iota);
fprintf(fid, 'I,%.10f\n', r.I);
fprintf(fid, 'g_pct,%.10f\n', r.g_pct);
fprintf(fid, 'beta_g,%.10f\n', r.beta_g);
fprintf(fid, 'mu_bar,%.10f\n', r.mu_bar);
fprintf(fid, 'z0,%.10f\n', r.z0);
fprintf(fid, 'kappa_I_bar,%.10f\n', r.kappa_I_bar);
fprintf(fid, 'hosios_epsilon,%.10f\n', r.hosios_epsilon);
fprintf(fid, 'hosios_gap,%.10f\n', r.hosios_gap);
end

function write_implied_bgp_tex(path, r)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by make_calibration_tables.m\n');
fprintf(fid, '\\begin{tabular}{lc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, 'Object & Value \\\\\n');
fprintf(fid, '\\midrule\n');
fprintf(fid, '$\\lambda$ & %.4f \\\\\n', r.lambda_d);
fprintf(fid, '$H^*$ & %.4f \\\\\n', r.H);
fprintf(fid, '$V^*$ & %.4f \\\\\n', r.V);
fprintf(fid, '$u^*$ & %.4f \\\\\n', r.u);
fprintf(fid, '$M^*$ & %.4f \\\\\n', r.M);
fprintf(fid, '$\\pi^*$ & %.4f \\\\\n', r.pi_m);
fprintf(fid, '$q^*$ & %.4f \\\\\n', r.q);
fprintf(fid, '$\\iota^*$ & %.4f \\\\\n', r.iota);
fprintf(fid, '$I^*$ & %.4f \\\\\n', r.I);
fprintf(fid, '$g^*$ (\\%% p.a.) & %.4f \\\\\n', r.g_pct);
fprintf(fid, '$\\bar{\\mu}$ & %.4f \\\\\n', r.mu_bar);
fprintf(fid, '$z_0$ & %.4f \\\\\n', r.z0);
fprintf(fid, '$\\bar{\\kappa}_I$ & %.4f \\\\\n', r.kappa_I_bar);
fprintf(fid, '$\\varepsilon(\\theta^*)$ & %.4f \\\\\n', r.hosios_epsilon);
fprintf(fid, '$\\phi-[1-\\varepsilon(\\theta^*)]$ & %.4f \\\\\n', r.hosios_gap);
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function write_xi_csv(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'xi,nu,g_pct,mu_bar,z0,kappa_I_bar,beta_g\n');
for k = 1:numel(rows)
    fprintf(fid, '%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n', ...
        rows(k).xi, rows(k).nu, rows(k).g_pct, rows(k).mu_bar, ...
        rows(k).z0, rows(k).kappa_I_bar, rows(k).beta_g);
end
end

function write_xi_tex(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by make_calibration_tables.m\n');
fprintf(fid, '\\begin{tabular}{cccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '$\\xi$ & $g^*$ (\\%% p.a.) & $\\bar{\\mu}$ & $z_0$ & $\\bar{\\kappa}_I$ & $\\beta^*$ \\\\\n');
fprintf(fid, '\\midrule\n');
for k = 1:numel(rows)
    fprintf(fid, '%.2f & %.4f & %.4f & %.4f & %.4f & %.4f \\\\\n', ...
        rows(k).xi, rows(k).g_pct, rows(k).mu_bar, rows(k).z0, ...
        rows(k).kappa_I_bar, rows(k).beta_g);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function write_aux_csv(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'param_name,param_value,mu_bar,z0,kappa_I_bar,g_pct,pi_m,q,iota\n');
for k = 1:numel(rows)
    fprintf(fid, '%s,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n', ...
        char(rows(k).param_name), rows(k).param_value, rows(k).mu_bar, rows(k).z0, ...
        rows(k).kappa_I_bar, rows(k).g_pct, rows(k).pi_m, rows(k).q, rows(k).iota);
end
end

function write_aux_tex(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by make_calibration_tables.m\n');
fprintf(fid, '\\begin{tabular}{ccccccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, 'Parameter & Value & $\\bar{\\mu}$ & $z_0$ & $\\bar{\\kappa}_I$ & $g^*$ (\\%%) & $\\pi^*$ & $q^*$ & $\\iota^*$ \\\\\n');
fprintf(fid, '\\midrule\n');
for k = 1:numel(rows)
    fprintf(fid, '%s & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f \\\\\n', ...
        tex_param_name(char(rows(k).param_name)), rows(k).param_value, rows(k).mu_bar, ...
        rows(k).z0, rows(k).kappa_I_bar, rows(k).g_pct, rows(k).pi_m, rows(k).q, rows(k).iota);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function name = tex_param_name(param_name)
switch param_name
    case 'gamma_V_bar'
        name = '$\tilde{\gamma}_V$';
    case 'chi_tilde'
        name = '$\tilde{\chi}$';
    case 'phi0'
        name = '$\tilde{\phi}_0$';
    otherwise
        name = param_name;
end
end
