%% =========================================================================
%%  make_irf_robustness.m — IRF robustness fans for Chapter 5
%% =========================================================================
%%  Produces two robustness fan figures (3×2 each, s and g only):
%%    irf_robustness_xi.pdf   — Sweep A: xi in {0.50, 0.60, ..., 1.00}
%%    irf_robustness_nu.pdf   — Sweep B: nu in {0.010, 0.014, ..., 0.025}
%%
%%  For each grid point the model is fully recalibrated and re-solved via
%%  Dynare first-order perturbation. IRFs are plotted as a shaded envelope
%%  (min/max across grid) with the baseline path as a solid line.
%%
%%  Inputs:  none (calibration from params.m; xi/nu grids are literals below).
%%  Outputs: outputs/irfs/irf_robustness_xi.pdf, irf_robustness_nu.pdf.
%%  Paper exhibit: Chapter 5 (fig:irf_robustness_xi, fig:irf_robustness_nu, sec:irf_robustness).
%%  One Dynare solve per grid point (11 total).
%% =========================================================================

close all;

cfg_base = params();
out_dir  = cfg_base.runtime.irf_dir;
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

T       = cfg_base.runtime.irf_horizon;
periods = 1:T;

% -------------------------------------------------------------------------
% Publication defaults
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

% -------------------------------------------------------------------------
% Variables and shocks to fan  (3 shocks × 2 variables = 6 panels)
%   s  — urbanisation margin
%   g  — growth rate (the externality object)
% -------------------------------------------------------------------------
shocks     = {'eps_mu',  'eps_kI',  'eps_gV'};
shock_lbls = {'matching shock $\varepsilon^\mu$', ...
              'construction shock $\varepsilon^{\kappa_I}$', ...
              'vacancy-cost shock $\varepsilon^{\gamma_V}$'};

vars     = {'s',   'g'};
var_lbls = {'Urban share $s_t$', 'Growth rate $g_t$'};
var_unit = {'lvl', 'pctpt'};

n_shocks = numel(shocks);
n_vars   = numel(vars);

% =========================================================================
% Sweep A: xi grid
% =========================================================================
xi_vals     = fliplr([0.50, 0.60, 0.70, 0.80, 0.90, 1.00]);
xi_baseline = 0.70;
n_xi        = numel(xi_vals);
irf_xi      = nan(n_xi, n_shocks, n_vars, T);

fprintf('=== Sweep A: xi robustness fan ===\n');
for k = 1:n_xi
    xi_k = xi_vals(k);
    fprintf('  xi = %.2f ... ', xi_k);
    try
        cfg_k = build_cfg_for_sweep(cfg_base, struct('xi', xi_k));
        res_k = run_dynare_model(cfg_k);
        irf_xi(k,:,:,:) = extract_irfs(res_k.oo_, res_k.M_, shocks, vars, var_unit, T);
        fprintf('ok\n');
    catch e
        % A non-converging or singular Dynare solve at one grid point leaves
        % irf_xi(k,:,:,:) as NaN (its preallocated value) rather than aborting
        % the whole sweep; plot_fan's envelope construction below skips NaN rows.
        warning('Sweep A: Dynare failed at xi=%.2f — %s', xi_k, e.message);
        fprintf('FAILED\n');
    end
end

[xi_sorted, idx_xi] = sort(xi_vals);
irf_xi = irf_xi(idx_xi,:,:,:);
xi_base_k = find(xi_sorted == xi_baseline);

plot_fan(irf_xi, xi_base_k, periods, shocks, shock_lbls, vars, var_lbls, var_unit, ...
    xi_sorted, '\xi', fullfile(out_dir,'irf_robustness_xi.pdf'));
fprintf('Sweep A figure saved.\n');

% =========================================================================
% Sweep B: nu grid
% =========================================================================
nu_vals     = [0.010, 0.014, 0.018, 0.022, 0.025];
nu_baseline = cfg_base.calibration.nu;
n_nu        = numel(nu_vals);
irf_nu      = nan(n_nu, n_shocks, n_vars, T);

fprintf('=== Sweep B: nu robustness fan ===\n');
for k = 1:n_nu
    nu_k = nu_vals(k);
    fprintf('  nu = %.4f ... ', nu_k);
    try
        cfg_k = build_cfg_for_sweep(cfg_base, struct('nu', nu_k));
        res_k = run_dynare_model(cfg_k);
        irf_nu(k,:,:,:) = extract_irfs(res_k.oo_, res_k.M_, shocks, vars, var_unit, T);
        fprintf('ok\n');
    catch e
        warning('Sweep B: Dynare failed at nu=%.4f — %s', nu_k, e.message);
        fprintf('FAILED\n');
    end
end

[~, nu_base_k] = min(abs(nu_vals - nu_baseline));

plot_fan(irf_nu, nu_base_k, periods, shocks, shock_lbls, vars, var_lbls, var_unit, ...
    nu_vals, '\nu', fullfile(out_dir,'irf_robustness_nu.pdf'));
fprintf('Sweep B figure saved.\n');

fprintf('\n=== Robustness fan figures saved to %s ===\n', out_dir);


%% =========================================================================
%% Local functions
%% =========================================================================

% calibrate_bgp_targets only recovers the BGP-inverted parameters and their
% implied steady state; it does not set the shock AR(1) persistences or the
% zero log-shock initial values (params.m adds those separately for the
% baseline cfg), so they are re-applied here after each re-calibration.
function cfg_k = build_cfg_for_sweep(cfg_base, overrides)
calibrated        = calibrate_bgp_targets(overrides);
cfg_k             = cfg_base;
cfg_k.calibration = calibrated.calibration;
cfg_k.bgp         = calibrated.bgp;
cfg_k.initval     = calibrated.initval;
cfg_k.calibration.rho_mu = cfg_base.calibration.rho_mu;
cfg_k.calibration.rho_kI = cfg_base.calibration.rho_kI;
cfg_k.calibration.rho_gV = cfg_base.calibration.rho_gV;
cfg_k.initval.log_mu = 0.0;
cfg_k.initval.log_kI = 0.0;
cfg_k.initval.log_gV = 0.0;
end


function irf_block = extract_irfs(oo_, M_, shocks, vars, var_unit, T)
n_shocks  = numel(shocks);
n_vars    = numel(vars);
irf_block = nan(n_shocks, n_vars, T);
ss        = oo_.steady_state;
vlist     = cellstr(M_.endo_names);
get_ss    = @(v) ss(strcmp(vlist, v));
for si = 1:n_shocks
    for vi = 1:n_vars
        field = sprintf('%s_%s', vars{vi}, shocks{si});
        if ~isfield(oo_.irfs, field)
            warning('Missing IRF field: %s', field); continue;
        end
        raw = oo_.irfs.(field)(1:T);
        switch var_unit{vi}
            case 'lvl',   irf_block(si,vi,:) = raw;
            case 'pct',   irf_block(si,vi,:) = 100 * raw / get_ss(vars{vi});
            case 'pctpt', irf_block(si,vi,:) = 100 * raw;
        end
    end
end
end


function plot_fan(irf_store, baseline_k, periods, shocks, shock_lbls, ...
                  vars, var_lbls, var_unit, grid_vals, param_sym, save_path)
%PLOT_FAN  3×2 publication-quality robustness fan figure.
TW   = 6.30;
FS   = 8.0;
FST  = 8.0;
FSS  = 9.0;
ZCOL = [0.72 0.72 0.72];
C_FILL = [0.12 0.30 0.57];
C_BASE = [0.12 0.30 0.57];
LW_BASE = 1.8;

n_shocks = numel(shocks);
n_vars   = numel(vars);
letters  = 'abcdefghi';
pidx     = 0;

fig = figure('Units','inches','Position',[1 1 TW TW*0.58]);
tl  = tiledlayout(n_shocks, n_vars, 'TileSpacing','tight','Padding','compact');

for si = 1:n_shocks
    for vi = 1:n_vars
        pidx = pidx + 1;
        ax   = nexttile;

        slice = squeeze(irf_store(:, si, vi, :));   % [n_grid × T]
        valid = ~all(isnan(slice), 2);

        if sum(valid) >= 2
            sv     = slice(valid, :);
            env_lo = min(sv, [], 1);
            env_hi = max(sv, [], 1);

            hold(ax,'on');
            fill(ax, [periods, fliplr(periods)], [env_lo, fliplr(env_hi)], ...
                C_FILL, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
            yline(ax, 0, '-', 'Color', ZCOL, 'LineWidth', 0.5);
            if baseline_k <= size(irf_store,1) && ~any(isnan(slice(baseline_k,:)))
                plot(ax, periods, slice(baseline_k,:), ...
                    'Color', C_BASE, 'LineWidth', LW_BASE);
            end
            hold(ax,'off');
        end

        ax.XLim      = [1 numel(periods)];
        ax.TickDir   = 'out';
        ax.Box       = 'off';
        ax.GridAlpha = 0.10;
        ax.GridColor = [0.72 0.72 0.72];
        grid(ax,'on');

        title(ax, sprintf('%s, %s', var_lbls{vi}, shock_lbls{si}), ...
            'Interpreter','latex','FontSize',FST);

        ylabel(ax, unit_label(var_unit{vi}), 'FontSize', FS);

        % panel label
        text(ax, 0.04, 0.97, ['(' letters(pidx) ')'], ...
            'Units','normalized','VerticalAlignment','top', ...
            'FontName','CMU Serif','FontSize',9,'FontWeight','bold');
    end
end

xlabel(tl,'Periods','FontName','CMU Serif','FontSize',FS);
grid_str = strjoin(arrayfun(@(v) sprintf('%.3g',v), grid_vals, ...
    'UniformOutput',false), ', ');
title(tl, sprintf(['Robustness: $%s \\in \\{%s\\}$\n' ...
    'Shaded envelope across grid; solid baseline.'], ...
    param_sym, grid_str), ...
    'Interpreter','latex','FontSize',FSS,'FontWeight','normal');

exportgraphics(fig, save_path, 'ContentType','vector');
end


function lbl = unit_label(unit_code)
switch unit_code
    case 'lvl',   lbl = 'Level dev.';
    case 'pct',   lbl = '\% dev.';
    case 'pctpt', lbl = 'Pct.-pt. dev.';
    otherwise,    lbl = '';
end
end
