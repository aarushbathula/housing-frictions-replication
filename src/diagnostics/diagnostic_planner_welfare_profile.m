%% =========================================================================
%%  diagnostic_planner_welfare_profile.m — V*(s) profile: planner vs CE
%% =========================================================================
%%  Not part of the canonical replication run. Not reported in the dissertation.
%%  Plots discounted lifetime welfare V*(s) for both the planner and the CE
%%  reconstruction across s in [0.50, 0.99], marking the two optima.
%%
%%  Illustrates the welfare content of D(s*_CE) > 0 (Chapter 3, eq:Dce):
%%  the CE is to the left of the planner's preferred s, and the vertical gap
%%  at s*_CE shows the cost of the under-urbanisation externality.
%%
%%  Output: outputs/welfare/diagnostic_welfare_profile.png
%%
%%  Inputs: none. Paper exhibit: none; illustrative diagnostic only.
%% =========================================================================

close all;

cfg        = params();
p          = cfg.calibration;
s_star_ce  = cfg.targets.s_star;
out_dir    = cfg.runtime.welfare_dir;
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

s_grid  = linspace(0.50, 0.99, 400);
V_ce    = nan(size(s_grid));
V_sp    = nan(size(s_grid));

for i = 1:numel(s_grid)
    ce = solve_bgp_for_s(s_grid(i), p);
    if ce.ok, V_ce(i) = ce.V_welfare; end

    sp = solve_planner_bgp_for_s(s_grid(i), p);
    if sp.ok, V_sp(i) = sp.V_welfare; end
end

%% -----------------------------------------------------------------------
%% Locate optima
%% -----------------------------------------------------------------------
planner_res  = solve_planner_grid(p, s_grid, NaN, 0.05);
s_sp_opt     = planner_res.s_sp;
V_sp_opt     = planner_res.sp.V_welfare;

ce_ref       = solve_bgp_for_s(s_star_ce, p);
V_ce_at_star = ce_ref.V_welfare;

welfare_gain_pct = 100 * (V_sp_opt - V_ce_at_star) / abs(V_ce_at_star);

%% -----------------------------------------------------------------------
%% Figure
%% -----------------------------------------------------------------------
c_blue  = [0.12 0.30 0.57];
c_red   = [0.75 0.15 0.15];
fs      = 11;

figure('Position', [100 100 720 460]);
hold on;

% Profiles
plot(s_grid, V_ce, 'Color', c_blue, 'LineWidth', 1.8, 'DisplayName', 'CE reconstruction');
plot(s_grid, V_sp, 'Color', c_red,  'LineWidth', 1.8, 'DisplayName', 'Planner');

% Vertical gap at s*_CE
plot([s_star_ce, s_star_ce], [V_ce_at_star, V_sp_opt], ...
    ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2, 'HandleVisibility', 'off');

% Optima markers
plot(s_star_ce, V_ce_at_star, 'o', ...
    'Color', c_blue, 'MarkerFaceColor', c_blue, 'MarkerSize', 7, 'HandleVisibility', 'off');
plot(s_sp_opt, V_sp_opt, 'o', ...
    'Color', c_red,  'MarkerFaceColor', c_red,  'MarkerSize', 7, 'HandleVisibility', 'off');

% Annotations
text(s_star_ce - 0.005, V_ce_at_star - 0.01, ...
    sprintf('CE $s^*=%.3f$', s_star_ce), ...
    'Interpreter', 'latex', 'FontSize', fs - 1, 'HorizontalAlignment', 'right');
text(s_sp_opt + 0.005, V_sp_opt, ...
    sprintf('SP $s^*=%.3f$', s_sp_opt), ...
    'Interpreter', 'latex', 'FontSize', fs - 1);

hold off;
yline(0, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'HandleVisibility', 'off');
xlabel('Urban share $s$',                    'Interpreter', 'latex', 'FontSize', fs);
ylabel('Lifetime welfare $V^*(s)$',          'Interpreter', 'latex', 'FontSize', fs);
title('Welfare profiles: planner vs CE reconstruction', 'FontSize', fs);
legend('Location', 'southwest', 'FontSize', fs - 1, 'Interpreter', 'latex');
grid on;
text(0.98, 0.02, 'Diagnostic — not reported in dissertation', ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'FontSize', 8, 'Color', [0.6 0.6 0.6]);

save_path = fullfile(out_dir, 'diagnostic_welfare_profile.png');
print('-dpng', '-r200', save_path);

%% -----------------------------------------------------------------------
%% Console report
%% -----------------------------------------------------------------------
fprintf('\nWELFARE PROFILE DIAGNOSTIC\n');
fprintf('  CE  s* = %.4f,  V*(s*_CE) = %.6f\n', s_star_ce, V_ce_at_star);
fprintf('  SP  s* = %.4f,  V*(s*_SP) = %.6f\n', s_sp_opt,  V_sp_opt);
fprintf('  Welfare gain from SP over CE: %.4f%%\n', welfare_gain_pct);
fprintf('  Figure saved to: %s\n\n', save_path);
