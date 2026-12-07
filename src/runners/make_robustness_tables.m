%% =========================================================================
%%  make_robustness_tables.m — Appendix C robustness tables for D(s*_CE)
%% =========================================================================
%%  Robustness of the Chapter 3 (Welfare) local diagnostic D(s*_CE) (eq:Dce)
%%  and Hosios gap across parameter variations. Tables appear in Appendix C
%%  (Additional Results).
%%
%%  Writes (to outputs/calibration/):
%%    sweep_phi.csv / .tex           — vary bargaining weight phi (sec:hosios)
%%    sweep_psi.csv / .tex           — vary urban amenity elasticity psi
%%    sweep_matching_form.csv / .tex — Cobb-Douglas vs exponential (BGP only;
%%                                     Dynare hardcodes the exponential form)
%%
%%  Inputs:  none (calibration from params.m; phi/psi grids are literals below).
%%  Outputs: outputs/calibration/sweep_phi.{csv,tex}, sweep_psi.{csv,tex},
%%           sweep_matching_form.{csv,tex}; console summary paragraph.
%%  Paper exhibit: Appendix C (Additional Results), sec:hosios.
%% =========================================================================

cfg = params();
out_dir = cfg.runtime.calibration_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

phi_vals = [0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70];
psi_vals = [0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08];

phi_rows = repmat(empty_phi_row(), numel(phi_vals), 1);
for k = 1:numel(phi_vals)
    phi_rows(k) = evaluate_phi_point(phi_vals(k));
end

psi_rows = repmat(empty_psi_row(), numel(psi_vals), 1);
for k = 1:numel(psi_vals)
    psi_rows(k) = evaluate_psi_point(psi_vals(k));
end

matching_rows = repmat(empty_matching_row(), 2, 1);
matching_rows(1) = evaluate_matching_point('Exponential', 'exponential');
matching_rows(2) = evaluate_matching_point('Cobb--Douglas', 'cobb_douglas');

write_phi_csv(fullfile(out_dir, 'sweep_phi.csv'), phi_rows);
write_phi_tex(fullfile(out_dir, 'sweep_phi.tex'), phi_rows);
write_psi_csv(fullfile(out_dir, 'sweep_psi.csv'), psi_rows);
write_psi_tex(fullfile(out_dir, 'sweep_psi.tex'), psi_rows);
write_matching_csv(fullfile(out_dir, 'sweep_matching_form.csv'), matching_rows);
write_matching_tex(fullfile(out_dir, 'sweep_matching_form.tex'), matching_rows);

print_phi(phi_rows);
print_psi(psi_rows);
print_matching(matching_rows);

fprintf('\n%s\n', build_summary_paragraph(phi_rows, psi_rows, matching_rows));
fprintf('Robustness sweep outputs written to %s\n', out_dir);


% Some (phi, psi, matching-form) values push the calibration inversion or
% BGP solve outside its interior-feasibility region (see the assertions in
% calibrate_bgp_targets.m and solve_bgp_for_s.m); the catch here records
% that as interior_bgp_exists = 0 rather than aborting the whole sweep.
function row = evaluate_phi_point(phi_val)
row = empty_phi_row();
row.phi = phi_val;

try
    c = calibrate_bgp_targets(struct('phi', phi_val));
    p = c.calibration;
    ce = solve_bgp_for_s(c.targets.s_star, p);
    local = local_wedge_diagnostic(c.targets.s_star, p);

    row.hosios_gap = c.diagnostics.hosios_gap;
    row.dWflow_ds = local.dWflow_ds;
    row.Omega_g = local.Omega_g;
    row.D_ce = local.D_ce;
    row.interior_bgp_exists = double(ce.ok && local.ok);
catch
    row.interior_bgp_exists = 0;
end
end

function row = evaluate_psi_point(psi_val)
row = empty_psi_row();
row.psi = psi_val;

try
    c = calibrate_bgp_targets(struct('psi', psi_val));
    p = c.calibration;
    ce = solve_bgp_for_s(c.targets.s_star, p);
    local = local_wedge_diagnostic(c.targets.s_star, p);

    row.z0 = p.z0;
    row.hosios_gap = c.diagnostics.hosios_gap;
    row.dWflow_ds = local.dWflow_ds;
    row.Omega_g = local.Omega_g;
    row.D_ce = local.D_ce;
    row.interior_bgp_exists = double(ce.ok && local.ok);
catch
    row.interior_bgp_exists = 0;
end
end

function row = evaluate_matching_point(label, matching_form)
row = empty_matching_row();
row.specification = string(label);

try
    c = calibrate_bgp_targets(struct('matching_form', matching_form));
    p = c.calibration;
    ce = solve_bgp_for_s(c.targets.s_star, p);
    local = local_wedge_diagnostic(c.targets.s_star, p);

    row.pi_m = c.bgp.pi_m;
    row.q = c.bgp.q;
    row.mu_bar = p.mu_bar;
    row.epsilon = matching_tightness_elasticity(c.targets.theta_star, p);
    row.hosios_gap = c.diagnostics.hosios_gap;
    row.dWflow_ds = local.dWflow_ds;
    row.Omega_g = local.Omega_g;
    row.D_ce = local.D_ce;
    row.interior_bgp_exists = double(ce.ok && local.ok);
catch
    row.interior_bgp_exists = 0;
end
end

function row = empty_phi_row()
row = struct( ...
    'phi', NaN, ...
    'hosios_gap', NaN, ...
    'dWflow_ds', NaN, ...
    'Omega_g', NaN, ...
    'D_ce', NaN, ...
    'interior_bgp_exists', 0);
end

function row = empty_psi_row()
row = struct( ...
    'psi', NaN, ...
    'z0', NaN, ...
    'hosios_gap', NaN, ...
    'dWflow_ds', NaN, ...
    'Omega_g', NaN, ...
    'D_ce', NaN, ...
    'interior_bgp_exists', 0);
end

function row = empty_matching_row()
row = struct( ...
    'specification', "", ...
    'pi_m', NaN, ...
    'q', NaN, ...
    'mu_bar', NaN, ...
    'epsilon', NaN, ...
    'hosios_gap', NaN, ...
    'dWflow_ds', NaN, ...
    'Omega_g', NaN, ...
    'D_ce', NaN, ...
    'interior_bgp_exists', 0);
end

function print_phi(rows)
fprintf('\nRobustness sweep A — vary phi\n');
fprintf('%-6s %-11s %-11s %-11s %-11s %-8s\n', ...
    'phi', 'Hosios', 'dW/ds', 'Omega_g', 'D_CE', 'BGP');
for k = 1:numel(rows)
    fprintf('%-6.2f %-11.4f %-11.4f %-11.4f %-11.4f %-8d\n', ...
        rows(k).phi, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce, rows(k).interior_bgp_exists);
end
end

function print_psi(rows)
fprintf('\nRobustness sweep B — vary psi\n');
fprintf('%-6s %-10s %-11s %-11s %-11s %-11s %-8s\n', ...
    'psi', 'z0', 'Hosios', 'dW/ds', 'Omega_g', 'D_CE', 'BGP');
for k = 1:numel(rows)
    fprintf('%-6.2f %-10.4f %-11.4f %-11.4f %-11.4f %-11.4f %-8d\n', ...
        rows(k).psi, rows(k).z0, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce, rows(k).interior_bgp_exists);
end
end

function print_matching(rows)
fprintf('\nRobustness check C — matching function\n');
fprintf('%-16s %-8s %-8s %-9s %-9s %-11s %-11s %-11s %-11s %-8s\n', ...
    'spec', 'pi*', 'q*', 'mu_bar', 'eps', 'Hosios', 'dW/ds', 'Omega_g', 'D_CE', 'BGP');
for k = 1:numel(rows)
    fprintf('%-16s %-8.4f %-8.4f %-9.4f %-9.4f %-11.4f %-11.4f %-11.4f %-11.4f %-8d\n', ...
        char(rows(k).specification), rows(k).pi_m, rows(k).q, rows(k).mu_bar, ...
        rows(k).epsilon, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce, rows(k).interior_bgp_exists);
end
end

function write_phi_csv(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'phi,hosios_gap,dWflow_ds,Omega_g,D_ce,interior_bgp_exists\n');
for k = 1:numel(rows)
    fprintf(fid, '%.10f,%.10f,%.10f,%.10f,%.10f,%d\n', ...
        rows(k).phi, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce, rows(k).interior_bgp_exists);
end
end

function write_phi_tex(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by make_robustness_tables.m\n');
fprintf(fid, '\\begin{tabular}{cccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '$\\phi$ & Hosios gap & $d\\tilde{\\mathcal{W}}^*/ds$ & $\\Omega^g$ & $D(s^*_{CE})$ & Interior BGP \\\\\n');
fprintf(fid, '\\midrule\n');
for k = 1:numel(rows)
    fprintf(fid, '%.2f & %.4f & %.4f & %.4f & %.4f & %d \\\\\n', ...
        rows(k).phi, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce, rows(k).interior_bgp_exists);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function write_psi_csv(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'psi,z0,hosios_gap,dWflow_ds,Omega_g,D_ce,interior_bgp_exists\n');
for k = 1:numel(rows)
    fprintf(fid, '%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%d\n', ...
        rows(k).psi, rows(k).z0, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce, rows(k).interior_bgp_exists);
end
end

function write_psi_tex(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by make_robustness_tables.m\n');
fprintf(fid, '\\begin{tabular}{ccccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '$\\psi$ & $z_0$ & Hosios gap & $d\\tilde{\\mathcal{W}}^*/ds$ & $\\Omega^g$ & $D(s^*_{CE})$ & Interior BGP \\\\\n');
fprintf(fid, '\\midrule\n');
for k = 1:numel(rows)
    fprintf(fid, '%.2f & %.4f & %.4f & %.4f & %.4f & %.4f & %d \\\\\n', ...
        rows(k).psi, rows(k).z0, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce, rows(k).interior_bgp_exists);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function write_matching_csv(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'specification,pi_m,q,mu_bar,epsilon,hosios_gap,dWflow_ds,Omega_g,D_ce,interior_bgp_exists\n');
for k = 1:numel(rows)
    fprintf(fid, '%s,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%d\n', ...
        char(rows(k).specification), rows(k).pi_m, rows(k).q, rows(k).mu_bar, ...
        rows(k).epsilon, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce, rows(k).interior_bgp_exists);
end
end

function write_matching_tex(path, rows)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%% Auto-generated by make_robustness_tables.m\n');
fprintf(fid, '\\begin{tabular}{ccccccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, 'Specification & $\\pi^*$ & $q^*$ & $\\bar{\\mu}$ & $\\varepsilon(\\theta^*)$ & Hosios gap & $d\\tilde{\\mathcal{W}}^*/ds$ & $\\Omega^g$ & $D(s^*_{CE})$ \\\\\n');
fprintf(fid, '\\midrule\n');
for k = 1:numel(rows)
    fprintf(fid, '%s & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f \\\\\n', ...
        char(rows(k).specification), rows(k).pi_m, rows(k).q, rows(k).mu_bar, ...
        rows(k).epsilon, rows(k).hosios_gap, rows(k).dWflow_ds, ...
        rows(k).Omega_g, rows(k).D_ce);
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function paragraph = build_summary_paragraph(phi_rows, psi_rows, matching_rows)
phi_text = summarize_sweep(phi_rows, 'phi');
psi_text = summarize_sweep(psi_rows, 'psi');

match_valid = [matching_rows.interior_bgp_exists] == 1 & isfinite([matching_rows.D_ce]);
if any(match_valid)
    D_vals = [matching_rows(match_valid).D_ce];
    sign_text = describe_sign_pattern(D_vals);
    detail_bits = strings(1, sum(match_valid));
    valid_rows = matching_rows(match_valid);
    for j = 1:numel(valid_rows)
        detail_bits(j) = sprintf('%s: D = %.4f', char(valid_rows(j).specification), valid_rows(j).D_ce);
    end
    match_text = sprintf(['Under matching-function robustness, %s and D ranges from %.4f to %.4f ' ...
        '(%s).'], sign_text, min(D_vals), max(D_vals), strjoin(cellstr(detail_bits), '; '));
else
    match_text = 'Under matching-function robustness, no admissible interior BGP was recovered.';
end

paragraph = sprintf('%s %s %s', phi_text, psi_text, match_text);
end

function text = summarize_sweep(rows, label)
exists = [rows.interior_bgp_exists] == 1;
if any(exists)
    D_vals = [rows(exists).D_ce];
    sign_text = describe_sign_pattern(D_vals);
else
    D_vals = NaN;
    sign_text = 'no admissible interior BGP was found';
end

break_mask = ~exists;
if any(break_mask)
    breaks = rows(break_mask);
    if strcmp(label, 'phi')
        vals = arrayfun(@(r) sprintf('%.2f', r.phi), breaks, 'UniformOutput', false);
    else
        vals = arrayfun(@(r) sprintf('%.2f', r.psi), breaks, 'UniformOutput', false);
    end
    break_text = sprintf('the interior branch fails at %s = {%s}', label, strjoin(vals, ', '));
else
    break_text = 'the interior branch exists throughout the sweep';
end

if all(~isfinite(D_vals))
    text = sprintf('Across the %s sweep, %s and %s.', label, sign_text, break_text);
else
    text = sprintf('Across the %s sweep, %s and D ranges from %.4f to %.4f; %s.', ...
        label, sign_text, min(D_vals), max(D_vals), break_text);
end
end

function text = describe_sign_pattern(values)
if all(values > 0)
    text = 'D(s^*_{CE}) remains strictly positive';
elseif all(values < 0)
    text = 'D(s^*_{CE}) remains strictly negative';
elseif all(values >= 0)
    text = 'D(s^*_{CE}) never turns negative';
elseif all(values <= 0)
    text = 'D(s^*_{CE}) never turns positive';
else
    text = 'D(s^*_{CE}) changes sign within the sweep';
end
end
