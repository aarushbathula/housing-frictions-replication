%% =========================================================================
%%  make_growth_foregone.m — growth-accounting illustration figure
%% =========================================================================
%%  Exports one figure to outputs/irfs/:
%%    growth_foregone.pdf   — compounding productivity paths (CE vs +10bp)
%%
%%  This is a growth-accounting illustration only, not a solved transition
%%  path. Both series compound from the calibrated decentralised BGP growth
%%  rate. No Dynare solve is required.
%%
%%  Inputs:  none (calibration from params.m).
%%  Outputs: outputs/irfs/growth_foregone.pdf.
%%  Paper exhibit: Chapter 5 §5.3 (fig:growth_foregone).
%% =========================================================================

close all;

cfg     = params();
out_dir = cfg.runtime.irf_dir;
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

set(0, 'defaultAxesFontName',  'CMU Serif');
set(0, 'defaultTextFontName',  'CMU Serif');
set(0, 'defaultAxesFontSize',  9.5);
set(0, 'defaultAxesTickDir',   'out');
set(0, 'defaultAxesBox',       'off');

T     = 40;
t     = 0:T;
g_ce  = cfg.bgp.g;
g_alt = g_ce + 0.001;

A_ce  = 100 * (1 + g_ce).^t;
A_alt = 100 * (1 + g_alt).^t;
gap40 = A_alt(end) - A_ce(end);

TW  = 6.30;
fig = figure('Units','inches','Position',[1 1 TW TW*0.52]);
hold on;

fill([t, fliplr(t)], [A_alt, fliplr(A_ce)], ...
    [0.85 0.85 0.85], 'EdgeColor','none', 'FaceAlpha', 0.6);

h1 = plot(t, A_ce,  'k-',  'LineWidth', 1.6);
h2 = plot(t, A_alt, 'k--', 'LineWidth', 1.6);

xlabel('Years after baseline', 'FontName','CMU Serif', 'FontSize', 9.5);
ylabel('Productivity index ($t = 0 \equiv 100$)', ...
    'Interpreter','latex', 'FontName','CMU Serif', 'FontSize', 9.5);

legend([h1, h2], ...
    {sprintf('CE baseline ($g^* = %.2f\\%%$)', g_ce*100), ...
     sprintf('+10bp path ($g^* + 0.10\\%%$)')}, ...
    'Interpreter','latex', 'Location','northwest', 'FontSize', 8.5, ...
    'FontName','CMU Serif', 'Box','off');

rel_gap40 = 100 * (A_alt(end) / A_ce(end) - 1);
text(36.5, (A_alt(end)+A_ce(end))/2 - 1.5, ...
    sprintf('$\\Delta_{40} = %.1f$ index pts (%.2f\\%%)', gap40, rel_gap40), ...
    'Interpreter','latex', 'HorizontalAlignment','right', ...
    'FontSize', 8, 'Color', [0.3 0.3 0.3], 'FontName','CMU Serif');

xlim([0 40]);
ylim([98, max(A_alt)*1.02]);
grid on;
set(gca, 'GridAlpha',0.10, 'GridColor',[0.72 0.72 0.72]);

exportgraphics(fig, fullfile(out_dir,'growth_foregone.pdf'), 'ContentType','vector');
fprintf('\n=== growth_foregone.pdf saved to %s ===\n', out_dir);
