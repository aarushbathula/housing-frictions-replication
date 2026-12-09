function out = make_equilibrium_regimes()
%MAKE_EQUILIBRIUM_REGIMES Global comparative statics of the selected CE equilibrium.
%   Sweeps kappa_I_bar, mu_bar and gamma_V_bar one at a time as multiples of
%   their calibrated values (no recalibration) and records, for each value,
%   every CE equilibrium and the selected (highest-s) one with its regime
%   (interior, pool_corner, rationing, rationing_pool; see
%   locate_ce_equilibria).
%
%   Added in v2. The v1 solver searched the interior regime only, so moderate
%   supply or matching shocks appeared to send the economy to the low-s trap.
%   This exhibit shows where each regime applies.
%
%   Inputs:  none.
%   Outputs: out — struct with one table per parameter; also writes
%            outputs/calibration/equilibrium_regimes.csv; the figure
%            outputs/irfs/equilibrium_regimes.pdf is drawn from that CSV by
%            plot_equilibrium_regimes.
%   Paper exhibit: v2 working paper, global comparative statics figure.

cfg = params();
p0 = cfg.calibration;

sweeps = { ...
    'kappa_I_bar', [0.40:0.10:0.90, 0.95, 1.00, 1.05, 1.10:0.10:2.50]; ...
    'mu_bar',      [0.50:0.10:0.90, 0.95, 1.00, 1.05, 1.10:0.10:2.00]; ...
    'gamma_V_bar', [0.25:0.125:0.875, 1.00, 1.25:0.25:3.00]};

csv_path = fullfile(cfg.runtime.calibration_dir, 'equilibrium_regimes.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'parameter,multiple,value,n_equilibria,selected_s,selected_regime,selected_theta,selected_q,selected_iota,selected_growth_pct,all_s,all_regimes\n');

out = struct();
for k = 1:size(sweeps, 1)
    name = sweeps{k, 1};
    mults = sweeps{k, 2};
    n = numel(mults);
    s_sel = nan(1, n);
    regime_sel = repmat({''}, 1, n);
    s_all = cell(1, n);

    for i = 1:n
        p = p0;
        p.(name) = mults(i) * p0.(name);
        eq = locate_ce_equilibria(p, 0.05, 0.98, 400);
        if isempty(eq)
            s_all{i} = [];
            fprintf(fid, '%s,%.4f,%.8f,0,,,,,,,,\n', name, mults(i), p.(name));
            continue;
        end
        s_all{i} = [eq.s];
        e = eq(end);
        s_sel(i) = e.s;
        regime_sel{i} = e.regime;
        fprintf(fid, '%s,%.4f,%.8f,%d,%.8f,%s,%.8f,%.8f,%.8f,%.6f,%s,%s\n', ...
            name, mults(i), p.(name), numel(eq), e.s, e.regime, e.theta, ...
            e.q, e.iota, 100 * e.g, ...
            strjoin(arrayfun(@(x) sprintf('%.6f', x), [eq.s], 'UniformOutput', false), ';'), ...
            strjoin({eq.regime}, ';'));
        fprintf('%-12s x%.3f: s* = %.4f (%s), %d equilibria\n', name, mults(i), ...
            e.s, e.regime, numel(eq));
    end

    out.(name) = struct('multiple', mults, 's_selected', s_sel, ...
        'regime_selected', {regime_sel}, 's_all', {s_all});
end
fclose(fid);

plot_equilibrium_regimes(csv_path, fullfile(cfg.runtime.irf_dir, 'equilibrium_regimes.pdf'));
end
