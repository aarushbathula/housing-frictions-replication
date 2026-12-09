function plot_equilibrium_regimes(csv_path, pdf_path)
%PLOT_EQUILIBRIUM_REGIMES Draw the equilibrium-regimes figure from its CSV.
%   Reads the CSV written by make_equilibrium_regimes and draws one panel per
%   swept parameter: every equilibrium in grey, the selected (highest-s)
%   equilibrium coloured by regime. Kept separate from the solve so the
%   figure can be redrawn without re-solving.
%
%   Inputs:  csv_path — outputs/calibration/equilibrium_regimes.csv.
%            pdf_path — outputs/irfs/equilibrium_regimes.pdf.
%   Outputs: none (writes the PDF).
%   Paper exhibit: v2 working paper, global comparative statics figure.

rows = read_rows(csv_path);

params_order = {'kappa_I_bar', 'mu_bar', 'gamma_V_bar'};
xlabels = {'\kappa_I (multiple of calibrated value)', ...
    '\mu (multiple of calibrated value)', ...
    '\gamma_V (multiple of calibrated value)'};
regimes = {'interior', 'pool_corner', 'rationing', 'rationing_pool'};
labels = {'Interior', 'Rural pool exhausted (\iota = 1-s)', ...
    'Matching cap binds (q = 1)', 'Both bounds bind'};
colors = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.49 0.18 0.56];

width = 11;
height = 3.6;
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 width height]);
set(fig, 'PaperUnits', 'inches', 'PaperSize', [width height], ...
    'PaperPosition', [0 0 width height]);

% Only regimes that occur somewhere in the sweep get a legend entry.
present = ismember(regimes, {rows.regime});

lefts = [0.06, 0.385, 0.71];
handles = zeros(1, numel(regimes));
for k = 1:numel(params_order)
    ax = axes('Position', [lefts(k), 0.17, 0.27, 0.75]);
    hold(ax, 'on');
    r = rows(strcmp({rows.parameter}, params_order{k}));
    for i = 1:numel(r)
        if ~isempty(r(i).all_s)
            plot(ax, r(i).multiple * ones(size(r(i).all_s)), r(i).all_s, '.', ...
                'Color', [0.7 0.7 0.7], 'MarkerSize', 8);
        end
    end
    for j = 1:numel(regimes)
        mask = strcmp({r.regime}, regimes{j});
        x = [r(mask).multiple];
        y = [r(mask).s];
        if isempty(x)
            x = NaN;  % keeps the regime in the legend if it occurs elsewhere
            y = NaN;
        end
        handles(j) = plot(ax, x, y, 'o', 'Color', colors(j, :), ...
            'MarkerFaceColor', colors(j, :), 'MarkerSize', 5);
    end
    plot(ax, [1 1], [0 1], 'k:');
    ylim(ax, [0 1]);
    xlabel(ax, xlabels{k});
    if k == 1
        ylabel(ax, 'Urban share s^*');
    end
    box(ax, 'on');
    hold(ax, 'off');
end

% The last panel is empty between the two branches, so the legend goes there.
legend(ax, handles(present), labels(present), 'Location', 'east');

print(fig, pdf_path, '-dpdf');
close(fig);
end

function rows = read_rows(csv_path)
fid = fopen(csv_path, 'r');
assert(fid > 0, 'Cannot open %s', csv_path);
fgetl(fid);  % header
rows = struct('parameter', {}, 'multiple', {}, 's', {}, 'regime', {}, 'all_s', {});
line = fgetl(fid);
while ischar(line)
    f = strsplit(line, ',', 'CollapseDelimiters', false);
    row.parameter = f{1};
    row.multiple = str2double(f{2});
    row.s = str2double(f{5});
    row.regime = f{6};
    if numel(f) >= 11 && ~isempty(f{11})
        row.all_s = str2double(strsplit(f{11}, ';'));
    else
        row.all_s = [];
    end
    rows(end + 1) = row; %#ok<AGROW>
    line = fgetl(fid);
end
fclose(fid);
end
