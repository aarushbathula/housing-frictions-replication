%% =========================================================================
%%  make_welfare_outputs.m — Welfare diagnostics aligned with the model writeup
%% =========================================================================
%%  Implements the BGP welfare objects reported in Chapter 3 (Welfare):
%%    - Welfare flow Wflow* = C* - chi*u* - phi0*(s*)^2          (eq:Wflow)
%%    - Hosios diagnostic phi - (1 - epsilon(theta*))             (eq:hosios, sec:hosios)
%%    - Growth wedge Omega^g = beta*nu*xi*s^(xi-1)*Vlife         (eq:Omega, sec:diagnostic)
%%    - Local CE wedge D(s*_CE) = dWflow/ds + Omega^g            (eq:Dce,   sec:diagnostic)
%%
%%  The CE baseline is loaded from the solved Dynare model (Chapter 5 calibration).
%%  The planner benchmark (Chapter 3, sec:welfare_scope) is computed as a
%%  constrained-efficient BGP choice over urbanisation and market tightness,
%%  without imposing Nash bargaining or the private investment FOC.
%%
%%  Important scope note:
%%    The planner benchmark remains a BGP comparison rather than a full Ramsey
%%    transition problem. The code matches the planner's BGP problem in the
%%    writeup more closely by choosing planner objects directly, without
%%    imposing private Nash bargaining or private investment FOCs.
%%    CE profile derivatives away from the Dynare point still use a reduced
%%    BGP reconstruction rather than the full household-side transition system.
%%
%%  Inputs:  none (calibration from params.m; runs Dynare via run_dynare_model).
%%  Outputs: outputs/welfare/welfare_summary.{csv,tex,txt},
%%           welfare_diagnostics.{csv,tex}, welfare_profile.png.
%%  Paper exhibit: Chapter 3 (eq:Wflow, eq:hosios, eq:Omega, eq:Dce; tab:ce, tab:wedge).
%%  One Dynare solve plus a 600-point planner grid search.
%% =========================================================================

cfg = params();
p = cfg.calibration;
out_dir = cfg.runtime.welfare_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

dynare_results = run_dynare_model(cfg);
ce = ce_from_dynare_results(dynare_results, p);
ce_local = local_wedge_diagnostic(ce.s, p);
assert(ce_local.ok, 'Local wedge diagnostic failed near s = %.6f.', ce.s);

planner_grid = solve_planner_grid(p, linspace(0.50, 0.99, 600), NaN, 0.05);
assert(planner_grid.ok, 'Planner search found no feasible steady states.');

s_valid = planner_grid.s_valid;
V_valid = planner_grid.V_valid;
flow_valid = planner_grid.flow_valid;
sp = planner_grid.sp;
planner_info = planner_grid.info;

ce_stats = welfare_stats(ce, p);
sp_stats = welfare_stats(sp, p);
delta_pct = 100 * (sp.V_welfare - ce.V_welfare) / ce.V_welfare;

summary = table( ...
    {'CE'; 'Planner'}, ...
    [ce.s; sp.s], ...
    [ce.g; sp.g], ...
    [ce.theta; sp.theta], ...
    [ce.H; sp.H], ...
    [ce.W_flow; sp.W_flow], ...
    [ce.V_welfare; sp.V_welfare], ...
    [ce_stats.epsilon_vacancy; sp_stats.epsilon_vacancy], ...
    [ce_stats.searcher_elasticity; sp_stats.searcher_elasticity], ...
    [ce_stats.hosios_gap; NaN], ...
    [ce_stats.numeric_flow_slope; sp_stats.numeric_flow_slope], ...
    [ce_stats.omega_g; sp_stats.omega_g], ...
    [ce_stats.numeric_wedge_residual; sp_stats.numeric_wedge_residual], ...
    'VariableNames', {'allocation', 's', 'g', 'theta', 'H', 'W_flow', ...
    'V_welfare', 'epsilon_vacancy', 'searcher_elasticity', 'ce_hosios_gap_reference', ...
    'numeric_flow_slope', 'Omega_g', 'numeric_wedge_residual'});

writetable(summary, fullfile(out_dir, 'welfare_summary.csv'));

diagnostics = table( ...
    {ce.source}, ...
    p.phi, ...
    ce_stats.epsilon_vacancy, ...
    ce_stats.searcher_elasticity, ...
    ce_stats.hosios_gap, ...
    ce_local.dWflow_ds, ...
    ce_local.Omega_g, ...
    ce_local.D_ce, ...
    ce_local.growth_share, ...
    ce.reconstruction_ok, ...
    ce.reconstruction_theta_gap, ...
    ce.reconstruction_flow_gap, ...
    ce.reconstruction_vlife_gap, ...
    s_valid(1), ...
    s_valid(end), ...
    {char(planner_info.method)}, ...
    planner_info.boundary_hit, ...
    planner_info.theta_boundary_hit, ...
    planner_info.objective_window_low, ...
    planner_info.objective_window_high, ...
    planner_info.theta_window_low, ...
    planner_info.theta_window_high, ...
    'VariableNames', {'ce_source', 'phi', 'epsilon_vacancy_ce', ...
    'searcher_share_ce', 'hosios_gap_ce', ...
    'ce_local_dWflow_ds', 'ce_local_Omega_g', 'ce_local_D', 'ce_local_growth_share', ...
    'ce_reconstruction_ok', 'ce_theta_gap', 'ce_flow_gap', ...
    'ce_vlife_gap', ...
    'feasible_s_min', 'feasible_s_max', 'planner_method', ...
    'planner_boundary_hit', 'planner_theta_boundary_hit', ...
    'objective_window_low', 'objective_window_high', ...
    'theta_window_low', 'theta_window_high'});
writetable(diagnostics, fullfile(out_dir, 'welfare_diagnostics.csv'));

write_text_summary(fullfile(out_dir, 'welfare_summary.txt'), ce_stats, sp_stats, ...
    delta_pct, p, planner_info, s_valid, ce_local);
write_latex_table(fullfile(out_dir, 'welfare_summary.tex'), ce_stats, sp_stats, delta_pct, p, ce_local);
write_latex_diagnostics(fullfile(out_dir, 'welfare_diagnostics.tex'), ce_stats, planner_info, p, s_valid, ce_local);
write_profile_figure(fullfile(out_dir, 'welfare_profile.png'), s_valid, V_valid, ...
    flow_valid, ce_stats, sp_stats, p);

fprintf('Welfare outputs written to %s\n', out_dir);

function ce = ce_from_dynare_results(results, p)
endo_names = cellstr(results.M_.endo_names);
ss = results.oo_.steady_state;

ce = struct();
ce.ok = true;
ce.mapping_type = 'ce';
ce.source = 'Dynare steady state';
ce.s = dynare_ss(ss, endo_names, 's');
ce.H = dynare_ss(ss, endo_names, 'H');
ce.V = dynare_ss(ss, endo_names, 'V');
ce.u = dynare_ss(ss, endo_names, 'u');
ce.theta = dynare_ss(ss, endo_names, 'theta');
ce.M = dynare_ss(ss, endo_names, 'M');
ce.q = dynare_ss(ss, endo_names, 'q');
ce.pi_m = dynare_ss(ss, endo_names, 'pi_m');
ce.iota = dynare_ss(ss, endo_names, 'iota');
ce.I = dynare_ss(ss, endo_names, 'I');
ce.r_tilde = dynare_ss(ss, endo_names, 'r_tilde');
ce.W_R = dynare_ss(ss, endo_names, 'W_R');
ce.W_S = dynare_ss(ss, endo_names, 'W_S');
ce.W_U = dynare_ss(ss, endo_names, 'W_U');
ce.J_F = dynare_ss(ss, endo_names, 'J_F');
ce.J_V = dynare_ss(ss, endo_names, 'J_V');
ce.Y = dynare_ss(ss, endo_names, 'Y_tilde');
ce.C = dynare_ss(ss, endo_names, 'C_tilde');
ce.W_flow = dynare_ss(ss, endo_names, 'W_agg');
ce.g = dynare_ss(ss, endo_names, 'g');
ce.beta_s = p.beta * (1 + ce.g);
ce.V_welfare = ce.W_flow / (1 - ce.beta_s);

% Cross-check: reconstructs the same BGP point via the closed-form
% solve_bgp_for_s path (rather than reading it off the Dynare steady state)
% and records the gap. A near-zero gap is an internal-consistency check
% between the two independent routes to the same equilibrium.
approx_ce = solve_bgp_for_s(ce.s, p);
ce.reconstruction_ok = approx_ce.ok;
if approx_ce.ok
    ce.reconstruction_theta_gap = approx_ce.theta - ce.theta;
    ce.reconstruction_flow_gap = approx_ce.W_flow - ce.W_flow;
    ce.reconstruction_vlife_gap = approx_ce.V_welfare - ce.V_welfare;
else
    ce.reconstruction_theta_gap = NaN;
    ce.reconstruction_flow_gap = NaN;
    ce.reconstruction_vlife_gap = NaN;
end
end

function value = dynare_ss(ss, endo_names, name)
idx = strcmp(endo_names, name);
assert(any(idx), 'Dynare steady state is missing endogenous variable %s.', name);
value = ss(idx);
end

function stats = welfare_stats(res, p)
stats = res;
stats.epsilon_vacancy = matching_tightness_elasticity(res.theta, p);
stats.searcher_elasticity = 1 - stats.epsilon_vacancy;
% The Hosios gap is only meaningful for the decentralised (CE) allocation,
% since it compares the bargained split phi to the search-side elasticity;
% the planner does not bargain, so this is left undefined for it.
if isfield(res, 'mapping_type') && strcmp(res.mapping_type, 'ce')
    stats.hosios_gap = p.phi - stats.searcher_elasticity;
else
    stats.hosios_gap = NaN;
end
stats.numeric_flow_slope = numeric_flow_slope(res.s, p, @(x, y) profile_solver(x, y, res.mapping_type));
stats.omega_g = growth_wedge(res, p);
stats.numeric_wedge_residual = stats.numeric_flow_slope + stats.omega_g;
end

function out = profile_solver(s, p, mapping_type)
switch mapping_type
    case 'planner'
        out = solve_planner_bgp_for_s(s, p);
    otherwise
        out = solve_bgp_for_s(s, p);
end
end

function write_text_summary(path, ce, sp, delta_pct, p, planner_info, s_valid, ce_local)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, 'WELFARE SUMMARY\n');
fprintf(fid, '===============\n\n');
fprintf(fid, 'Decentralized equilibrium (CE)\n');
fprintf(fid, '  Source:                         %s\n', ce.source);
fprintf(fid, '  Urban share s*:                 %.6f\n', ce.s);
fprintf(fid, '  Growth rate g* (%% p.a.):        %.4f\n', 100 * ce.g);
fprintf(fid, '  Tightness theta*:               %.6f\n', ce.theta);
fprintf(fid, '  Flow welfare Wflow*:            %.6f\n', ce.W_flow);
fprintf(fid, '  Lifetime welfare Vlife*:        %.6f\n', ce.V_welfare);
fprintf(fid, '  Vacancy elasticity epsilon:     %.6f\n', ce.epsilon_vacancy);
fprintf(fid, '  Searcher share 1-epsilon:       %.6f\n', ce.searcher_elasticity);
fprintf(fid, '  Hosios gap phi-(1-epsilon):     %.6f\n', ce.hosios_gap);
fprintf(fid, '  Total dWflow/ds along CE path:  %.6f\n', ce.numeric_flow_slope);
fprintf(fid, '  Omega^g = beta*nu*xi*s^(xi-1)*Vlife: %.6f\n', ce.omega_g);
fprintf(fid, '  Total wedge residual:           %.6f\n\n', ce.numeric_wedge_residual);
fprintf(fid, '  Local dWflow/ds at CE:          %.6f\n', ce_local.dWflow_ds);
fprintf(fid, '  Local Omega^g at CE:            %.6f\n', ce_local.Omega_g);
fprintf(fid, '  Local diagnostic D(s*_CE):      %.6f\n', ce_local.D_ce);
fprintf(fid, '  Growth share of wedge (%%):      %.4f\n\n', ce_local.growth_share);

fprintf(fid, 'Planner benchmark (constrained-efficient BGP benchmark)\n');
fprintf(fid, '  Urban share s*:                 %.6f\n', sp.s);
fprintf(fid, '  Growth rate g* (%% p.a.):        %.4f\n', 100 * sp.g);
fprintf(fid, '  Tightness theta*:               %.6f\n', sp.theta);
fprintf(fid, '  Flow welfare Wflow*:            %.6f\n', sp.W_flow);
fprintf(fid, '  Lifetime welfare Vlife*:        %.6f\n', sp.V_welfare);
fprintf(fid, '  Vacancy elasticity epsilon:     %.6f\n', sp.epsilon_vacancy);
fprintf(fid, '  Searcher share 1-epsilon:       %.6f\n', sp.searcher_elasticity);
fprintf(fid, '  Total dWflow/ds along planner path: %.6f\n', sp.numeric_flow_slope);
fprintf(fid, '  Omega^g = beta*nu*xi*s^(xi-1)*Vlife: %.6f\n', sp.omega_g);
fprintf(fid, '  Total wedge residual:           %.6f\n\n', sp.numeric_wedge_residual);

fprintf(fid, 'Comparison\n');
fprintf(fid, '  Delta = (Vlife_SP - Vlife_CE) / Vlife_CE * 100: %.4f%%%%\n', delta_pct);
fprintf(fid, '  Planner selection method:                          %s\n', char(planner_info.method));
fprintf(fid, '  Feasible s range on the grid:                      [%.6f, %.6f]\n', ...
    s_valid(1), s_valid(end));
fprintf(fid, '  Planner benchmark hits feasible s boundary:        %d\n', planner_info.boundary_hit);
fprintf(fid, '  Planner inner theta search hits boundary:          %d\n\n', planner_info.theta_boundary_hit);

fprintf(fid, 'Interpretation\n');
fprintf(fid, '  The script follows the welfare section of Model-Architecture-Consistency-Fixed.tex.\n');
fprintf(fid, '  The Hosios diagnostic uses phi - (1 - epsilon(theta)). A zero gap implies\n');
fprintf(fid, '  that the searcher surplus share matches the search-side elasticity in the\n');
fprintf(fid, '  decentralized benchmark. A non-zero Hosios gap identifies a search-side\n');
fprintf(fid, '  congestion distortion; it does not by itself measure the separate growth\n');
fprintf(fid, '  wedge Omega^g. The near-zero local dWflow/ds at the decentralized benchmark\n');
fprintf(fid, '  is an envelope consequence of free entry, not evidence that the search wedge\n');
fprintf(fid, '  is quantitatively small. Any full-system Hosios counterfactual should be\n');
fprintf(fid, '  treated as a separate branch-selection exercise rather than read off from\n');
fprintf(fid, '  the local slope. Under the planner benchmark, the total slope is the\n');
fprintf(fid, '  economically relevant object\n');
fprintf(fid, '  because the planner also adjusts tightness and housing capacity when s changes.\n\n');

fprintf(fid, 'Scope note\n');
fprintf(fid, '  This remains a constrained-efficient BGP benchmark rather than a full\n');
fprintf(fid, '  Ramsey planner. For each urban share, the code chooses planner-optimal\n');
fprintf(fid, '  tightness/housing capacity subject to matching, housing accumulation, and\n');
fprintf(fid, '  resource feasibility, without imposing private bargaining or investment\n');
fprintf(fid, '  conditions. The wedge equations are therefore diagnostics rather than the\n');
fprintf(fid, '  direct optimizer, and the CE derivative path away from the solved Dynare\n');
fprintf(fid, '  point still uses a reduced BGP reconstruction.\n');
end

function write_latex_table(path, ce, sp, delta_pct, p, ce_local)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, '%% Auto-generated by make_welfare_outputs.m\n');
fprintf(fid, '\\begin{tabular}{lcc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, 'Quantity & Decentralized & Planner \\\\\n');
fprintf(fid, '\\midrule\n');
fprintf(fid, 'Urban share $s^*$ & %.4f & %.4f \\\\\n', ce.s, sp.s);
fprintf(fid, 'Growth rate $g^*$ (%% p.a.) & %.4f & %.4f \\\\\n', 100 * ce.g, 100 * sp.g);
fprintf(fid, 'Housing stock $H^*$ & %.4f & %.4f \\\\\n', ce.H, sp.H);
fprintf(fid, 'Tightness $\\theta^*$ & %.4f & %.4f \\\\\n', ce.theta, sp.theta);
fprintf(fid, 'Welfare flow $\\tilde{\\mathcal{W}}^*$ & %.4f & %.4f \\\\\n', ce.W_flow, sp.W_flow);
fprintf(fid, 'Lifetime welfare $\\mathcal{V}^*$ & %.4f & %.4f \\\\\n', ce.V_welfare, sp.V_welfare);
fprintf(fid, 'Vacancy elasticity $\\varepsilon(\\theta^*)$ & %.4f & %.4f \\\\\n', ce.epsilon_vacancy, sp.epsilon_vacancy);
fprintf(fid, 'Searcher share $1-\\varepsilon(\\theta^*)$ & %.4f & %.4f \\\\\n', ce.searcher_elasticity, sp.searcher_elasticity);
fprintf(fid, '$\\Omega^g = \\beta\\nu\\xi (s^*)^{\\xi-1} \\mathcal{V}^*$ & %.4f & %.4f \\\\\n', ce.omega_g, sp.omega_g);
fprintf(fid, '\\midrule\n');
fprintf(fid, 'Flow welfare derivative $d\\tilde{\\mathcal{W}}^*/ds$ & \\multicolumn{2}{c}{%.4f} \\\\\n', ce_local.dWflow_ds);
fprintf(fid, 'Growth wedge $\\Omega^g(s^*_{CE})$ & \\multicolumn{2}{c}{%.4f} \\\\\n', ce_local.Omega_g);
fprintf(fid, 'Local welfare diagnostic $D(s^*_{CE})$ & \\multicolumn{2}{c}{%.4f} \\\\\n', ce_local.D_ce);
fprintf(fid, 'Growth share of wedge (\\%%) & \\multicolumn{2}{c}{%.4f} \\\\\n', ce_local.growth_share);
fprintf(fid, 'Welfare gap $\\Delta$ (%%) & \\multicolumn{2}{c}{%.4f} \\\\\n', delta_pct);
fprintf(fid, 'Hosios gap $\\phi - [1-\\varepsilon(\\theta^*_{CE})]$ & \\multicolumn{2}{c}{%.4f} \\\\\n', ce.hosios_gap);
fprintf(fid, 'Growth exponent $\\xi$ & \\multicolumn{2}{c}{%.2f} \\\\\n', p.xi);
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function write_latex_diagnostics(path, ce, planner_info, p, s_valid, ce_local)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, '%% Auto-generated by make_welfare_outputs.m\n');
fprintf(fid, '\\begin{tabular}{lc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, 'Diagnostic & Value \\\\\n');
fprintf(fid, '\\midrule\n');
fprintf(fid, '$\\phi$ & %.4f \\\\\n', p.phi);
fprintf(fid, 'CE source & %s \\\\\n', ce.source);
fprintf(fid, '$\\varepsilon(\\theta^*_{CE})$ & %.4f \\\\\n', ce.epsilon_vacancy);
fprintf(fid, '$1-\\varepsilon(\\theta^*_{CE})$ & %.4f \\\\\n', ce.searcher_elasticity);
fprintf(fid, '$\\phi - [1-\\varepsilon(\\theta^*_{CE})]$ & %.4f \\\\\n', ce.hosios_gap);
fprintf(fid, 'CE reconstruction succeeds & %d \\\\\n', ce.reconstruction_ok);
fprintf(fid, 'CE $\\theta$ gap (approx$-$Dynare) & %.4e \\\\\n', ce.reconstruction_theta_gap);
fprintf(fid, 'CE flow gap (approx$-$Dynare) & %.4e \\\\\n', ce.reconstruction_flow_gap);
fprintf(fid, 'CE lifetime gap (approx$-$Dynare) & %.4e \\\\\n', ce.reconstruction_vlife_gap);
fprintf(fid, 'Total numeric $d\\tilde{\\mathcal{W}}/ds$ at CE & %.4f \\\\\n', ce.numeric_flow_slope);
fprintf(fid, '$\\Omega^g$ at CE & %.4f \\\\\n', ce.omega_g);
fprintf(fid, 'Local $d\\tilde{\\mathcal{W}}^*/ds$ at CE & %.4f \\\\\n', ce_local.dWflow_ds);
fprintf(fid, 'Local $D(s^*_{CE})$ & %.4f \\\\\n', ce_local.D_ce);
fprintf(fid, 'Growth share of local wedge (\\%%) & %.4f \\\\\n', ce_local.growth_share);
fprintf(fid, 'Feasible $s$ range & [%.4f, %.4f] \\\\\n', s_valid(1), s_valid(end));
fprintf(fid, 'Planner method & %s \\\\\n', char(planner_info.method));
fprintf(fid, 'Planner hits $s$ boundary & %d \\\\\n', planner_info.boundary_hit);
fprintf(fid, 'Planner hits $\\theta$ boundary & %d \\\\\n', planner_info.theta_boundary_hit);
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
end

function write_profile_figure(path, s_valid, V_valid, flow_valid, ce, sp, p)
figure('Name', 'Welfare Profile', 'Position', [100 100 1100 450]);

subplot(1, 2, 1);
plot(s_valid, V_valid, 'LineWidth', 2, 'Color', [0.12 0.30 0.57]);
hold on;
xline(ce.s, '--', 'Color', [0.75 0.15 0.15], 'LineWidth', 1.5);
xline(sp.s, '--', 'Color', [0.15 0.55 0.25], 'LineWidth', 1.5);
plot(ce.s, ce.V_welfare, 'o', 'MarkerSize', 7, ...
    'MarkerFaceColor', [0.75 0.15 0.15], 'MarkerEdgeColor', 'none');
plot(sp.s, sp.V_welfare, 's', 'MarkerSize', 7, ...
    'MarkerFaceColor', [0.15 0.55 0.25], 'MarkerEdgeColor', 'none');
xlabel('Urban share $s$', 'Interpreter', 'latex');
ylabel('Lifetime welfare $\mathcal{V}^*(s)$', 'Interpreter', 'latex');
title('Lifetime welfare profile');
grid on;

subplot(1, 2, 2);
yyaxis left;
plot(s_valid, flow_valid, 'LineWidth', 2, 'Color', [0.12 0.30 0.57]);
ylabel('Flow welfare');
yyaxis right;
plot(s_valid, 100 * p.nu * s_valid.^p.xi, '-.', 'LineWidth', 2, 'Color', [0.85 0.45 0.10]);
ylabel('Growth rate (% p.a.)');
xlabel('Urban share $s$', 'Interpreter', 'latex');
title('Flow welfare and growth');
grid on;

exportgraphics(gcf, path, 'Resolution', 200);
end

% Prefers a centred difference; falls back to a one-sided difference if s is
% close enough to the [0.001, 0.999] feasibility boundary that one side is
% infeasible.
function slope = numeric_flow_slope(s, p, solver)
h = 1e-4;
center = solver(s, p);
left = solver(max(0.001, s - h), p);
right = solver(min(0.999, s + h), p);

if left.ok && right.ok
    slope = (right.W_flow - left.W_flow) / (2 * h);
elseif center.ok && right.ok
    slope = (right.W_flow - center.W_flow) / h;
elseif center.ok && left.ok
    slope = (center.W_flow - left.W_flow) / h;
else
    slope = NaN;
end
end
