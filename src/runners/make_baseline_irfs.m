%% =========================================================================
%%  make_baseline_irfs.m — baseline impulse-response figures
%% =========================================================================
%%  Exports three publication-quality vector PDF figures to outputs/irfs/:
%%    irf_matching_efficiency.pdf  — matching efficiency shock         (2×3)
%%    irf_construction_cost.pdf    — construction cost shock           (2×3)
%%    irf_vacancy_cost.pdf         — vacancy carrying-cost shock       (2×2)
%%
%%  Main-text panel selection (Appendix C holds displaced panels):
%%    mu:     fill rate, entry, tightness / urban share, growth, welfare
%%    kappa:  investment, housing stock, urban share / growth, consumption, welfare
%%    gammaV: vacant unit value, urban share / growth rate, welfare
%%
%%  Inputs:  none (calibration from params.m; runs Dynare via run_dynare_model).
%%  Outputs: outputs/irfs/irf_matching_efficiency.pdf, irf_construction_cost.pdf,
%%           irf_vacancy_cost.pdf.
%%  Paper exhibit: Chapter 5 (fig:irf_mu, fig:irf_kappa, fig:irf_gammaV).
%%  One Dynare solve.
%% =========================================================================

close all;

cfg = params();
out_dir = cfg.runtime.irf_dir;
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

results = run_dynare_model(cfg);
oo_ = results.oo_;
M_  = results.M_;

T       = cfg.runtime.irf_horizon;
periods = 1:T;

% -------------------------------------------------------------------------
% Publication defaults — CMU Serif matches Computer Modern in the LaTeX doc
% -------------------------------------------------------------------------
set(0, 'defaultAxesFontName',  'CMU Serif');
set(0, 'defaultTextFontName',  'CMU Serif');
set(0, 'defaultAxesFontSize',  9.5);
set(0, 'defaultAxesTickDir',   'out');
set(0, 'defaultAxesBox',       'off');
set(0, 'defaultAxesXColor',    [0.15 0.15 0.15]);
set(0, 'defaultAxesYColor',    [0.15 0.15 0.15]);
set(0, 'defaultAxesGridAlpha', 0.10);
set(0, 'defaultAxesGridColor', [0.72 0.72 0.72]);

LW   = 1.6;                      % data line weight
FS   = 9.5;                      % axis label / tick font size
FST  = 9.5;                      % panel title font size
FSS  = 10.5;                     % figure suptitle font size
TW   = 6.30;                     % text width in inches (A4, 1 in margins)
ZCOL = [0.72 0.72 0.72];         % zero-reference line colour

c_blue   = [0.12 0.30 0.57];
c_red    = [0.75 0.15 0.15];
c_green  = [0.15 0.55 0.25];
c_orange = [0.85 0.45 0.10];
c_grey   = [0.40 0.40 0.40];

% pct expresses an IRF as a percent deviation from its own steady state
% (appropriate for variables like q, iota, theta whose level is not
% otherwise meaningful); lvl leaves the raw deviation from steady state
% (used for s, H, and g, where the level/percentage-point deviation is the
% economically meaningful unit — see the panel-specific y-axis labels below).
get_irf = @(v,sh) get_irf_series(oo_, v, sh);
ss      = oo_.steady_state;
vn      = cellstr(M_.endo_names);
get_ss  = @(v) ss(strcmp(vn, v));
pct     = @(v,sh) 100 * get_irf(v,sh) / get_ss(v);
lvl     = @(v,sh) get_irf(v,sh);

% =========================================================================
% Figure 1: Matching efficiency shock  (2×3)
% =========================================================================
fig = figure('Units','inches','Position',[1 1 TW TW*0.55]);
tl  = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

ax = nexttile;
irf_panel(ax, periods, pct('q','eps_mu'), c_green, LW, ZCOL);
title(ax,'Fill rate $q_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'a');

ax = nexttile;
irf_panel(ax, periods, pct('iota','eps_mu'), c_orange, LW, ZCOL);
title(ax,'Entry $\iota_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'b');

ax = nexttile;
irf_panel(ax, periods, pct('theta','eps_mu'), c_red, LW, ZCOL);
title(ax,'Tightness $\theta_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'c');

ax = nexttile;
irf_panel(ax, periods, lvl('s','eps_mu'), c_blue, LW, ZCOL);
title(ax,'Urban share $s_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'Level dev.','FontSize',FS); panel_label(ax,'d');

ax = nexttile;
irf_panel(ax, periods, 100*lvl('g','eps_mu'), c_orange, LW, ZCOL);
title(ax,'Growth rate $g_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'Pct.-pt. dev.','FontSize',FS); panel_label(ax,'e');

ax = nexttile;
irf_panel(ax, periods, pct('W_agg','eps_mu'), c_grey, LW, ZCOL);
title(ax,'Welfare flow $\tilde{W}_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'f');

xlabel(tl,'Periods','FontName','CMU Serif','FontSize',FS);
title(tl, ...
    'Impulse Responses to $+1\%$ Matching Efficiency Shock ($\varepsilon^\mu$)', ...
    'Interpreter','latex','FontSize',FSS,'FontWeight','normal');
exportgraphics(fig, fullfile(out_dir,'irf_matching_efficiency.pdf'),'ContentType','vector');

% =========================================================================
% Figure 2: Construction cost shock  (2×3)
% =========================================================================
fig = figure('Units','inches','Position',[1 1 TW TW*0.55]);
tl  = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

ax = nexttile;
irf_panel(ax, periods, pct('I','eps_kI'), c_red, LW, ZCOL);
title(ax,'Investment $I_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'a');

ax = nexttile;
irf_panel(ax, periods, lvl('H','eps_kI'), c_blue, LW, ZCOL);
title(ax,'Housing stock $H_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'Level dev.','FontSize',FS); panel_label(ax,'b');

ax = nexttile;
irf_panel(ax, periods, lvl('s','eps_kI'), c_green, LW, ZCOL);
title(ax,'Urban share $s_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'Level dev.','FontSize',FS); panel_label(ax,'c');

ax = nexttile;
irf_panel(ax, periods, 100*lvl('g','eps_kI'), c_orange, LW, ZCOL);
title(ax,'Growth rate $g_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'Pct.-pt. dev.','FontSize',FS); panel_label(ax,'d');

ax = nexttile;
irf_panel(ax, periods, pct('C_tilde','eps_kI'), c_grey, LW, ZCOL);
title(ax,'Consumption $\tilde{C}_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'e');

ax = nexttile;
irf_panel(ax, periods, pct('W_agg','eps_kI'), c_blue, LW, ZCOL);
title(ax,'Welfare flow $\tilde{W}_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'f');

xlabel(tl,'Periods','FontName','CMU Serif','FontSize',FS);
title(tl, ...
    'Impulse Responses to $+1\%$ Construction Cost Shock ($\varepsilon^{\kappa_I}$)', ...
    'Interpreter','latex','FontSize',FSS,'FontWeight','normal');
exportgraphics(fig, fullfile(out_dir,'irf_construction_cost.pdf'),'ContentType','vector');

% =========================================================================
% Figure 3: Vacancy carrying cost shock  (2×2)
% =========================================================================
fig = figure('Units','inches','Position',[1 1 TW*0.68 TW*0.52]);
tl  = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

ax = nexttile;
irf_panel(ax, periods, pct('J_V','eps_gV'), c_blue, LW, ZCOL);
title(ax,'Vacant unit value $\tilde{J}^V_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'a');

ax = nexttile;
irf_panel(ax, periods, lvl('s','eps_gV'), c_orange, LW, ZCOL);
title(ax,'Urban share $s_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'Level dev.','FontSize',FS); panel_label(ax,'b');

ax = nexttile;
irf_panel(ax, periods, 100*lvl('g','eps_gV'), c_red, LW, ZCOL);
title(ax,'Growth rate $g_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'Pct.-pt. dev.','FontSize',FS); panel_label(ax,'c');

ax = nexttile;
irf_panel(ax, periods, pct('W_agg','eps_gV'), c_grey, LW, ZCOL);
title(ax,'Welfare flow $\tilde{W}_t$','Interpreter','latex','FontSize',FST);
ylabel(ax,'% dev.','FontSize',FS); panel_label(ax,'d');

xlabel(tl,'Periods','FontName','CMU Serif','FontSize',FS);
title(tl, ...
    'Impulse Responses to $+1\%$ Vacancy Carrying Cost Shock ($\varepsilon^{\gamma_V}$)', ...
    'Interpreter','latex','FontSize',FSS,'FontWeight','normal');
exportgraphics(fig, fullfile(out_dir,'irf_vacancy_cost.pdf'),'ContentType','vector');

fprintf('\n=== IRF figures saved to %s ===\n', out_dir);

% =========================================================================
% Local functions
% =========================================================================

function irf_panel(ax, periods, data, col, lw, zcol)
%IRF_PANEL  Plot one IRF with consistent publication styling.
hold(ax,'on');
yline(ax, 0, '-', 'Color', zcol, 'LineWidth', 0.5);
plot(ax, periods, data, 'Color', col, 'LineWidth', lw);
hold(ax,'off');
ax.XLim      = [1 numel(periods)];
ax.TickDir   = 'out';
ax.Box       = 'off';
ax.GridAlpha = 0.10;
ax.GridColor = [0.72 0.72 0.72];
grid(ax,'on');
end

function panel_label(ax, letter)
%PANEL_LABEL  Add bold (a)/(b)/... in the top-left corner of an axes.
text(ax, 0.04, 0.97, ['(' letter ')'], ...
    'Units','normalized', 'VerticalAlignment','top', ...
    'FontName','CMU Serif', 'FontSize',9, 'FontWeight','bold');
end

function series = get_irf_series(oo_struct, var, shock)
% Dynare's stoch_simul stores each variable/shock IRF pair under
% oo_.irfs.(varname_shockname), e.g. oo_.irfs.s_eps_mu.
field_name = sprintf('%s_%s', var, shock);
assert(isfield(oo_struct.irfs, field_name), 'Missing IRF series: %s', field_name);
series = oo_struct.irfs.(field_name);
end
