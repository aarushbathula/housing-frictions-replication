function summary = phi_supply_sensitivity()
%PHI_SUPPLY_SENSITIVITY Compare phi-cliff locations across housing supply parameters.
%   Not part of the canonical replication workflow and not reported in the
%   dissertation. Optional diagnostic exploring how the CE free-entry root
%   structure shifts as kappa_I_bar and gamma_V_bar vary around baseline.
%
%   Inputs:  none. Outputs: summary — table also written to
%            outputs/welfare/phi_supply_sensitivity_summary.{csv,txt}.
%   Paper exhibit: none; solver-behaviour diagnostic only.

cfg = params();
p0 = cfg.calibration;
out_dir = cfg.runtime.welfare_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

cases = { ...
    struct('label', 'kappa_half',   'overrides', struct('kappa_I_bar', 0.5 * p0.kappa_I_bar)), ...
    struct('label', 'kappa_double', 'overrides', struct('kappa_I_bar', 2.0 * p0.kappa_I_bar)), ...
    struct('label', 'gamma_0p005',  'overrides', struct('gamma_V_bar', 0.005)), ...
    struct('label', 'gamma_0p02',   'overrides', struct('gamma_V_bar', 0.020))};

coarse_grid = 0.50:0.005:0.59;
probe_s = 0.85;
rows = repmat(empty_summary_row(), numel(cases), 1);

for k = 1:numel(cases)
    case_k = cases{k};
    coarse_name = ['phi_' case_k.label '_coarse'];
    coarse = phi_continuation_diagnostic(coarse_grid, probe_s, ...
        case_k.overrides, coarse_name);
    coarse_rows = coarse.rows;

    % Coarse-to-fine bracketing: find where the high-s branch last exists
    % and first disappears on the coarse 0.005 grid ("the cliff"), then
    % re-run phi_continuation_diagnostic on a finer 0.001 grid restricted to
    % that bracket to localise the cliff more precisely.
    last_good_idx = find(isfinite(coarse_rows.high_branch_root), 1, 'last');
    first_bad_idx = find(~isfinite(coarse_rows.high_branch_root), 1, 'first');

    fine_lo = NaN;
    fine_hi = NaN;
    fine_name = '';
    if ~isempty(last_good_idx) && ~isempty(first_bad_idx) && first_bad_idx > last_good_idx
        fine_grid = coarse_rows.phi(last_good_idx):0.001:coarse_rows.phi(first_bad_idx);
        fine_name = ['phi_' case_k.label '_fine'];
        fine = phi_continuation_diagnostic(fine_grid, probe_s, ...
            case_k.overrides, fine_name);
        fine_rows = fine.rows;
        fine_last_good = find(isfinite(fine_rows.high_branch_root), 1, 'last');
        fine_first_bad = find(~isfinite(fine_rows.high_branch_root), 1, 'first');
        if ~isempty(fine_last_good)
            fine_lo = fine_rows.phi(fine_last_good);
        end
        if ~isempty(fine_first_bad)
            fine_hi = fine_rows.phi(fine_first_bad);
        end
    end

    rows(k).label = string(case_k.label);
    rows(k).kappa_I_bar = get_override_or_default(case_k.overrides, 'kappa_I_bar', p0.kappa_I_bar);
    rows(k).gamma_V_bar = get_override_or_default(case_k.overrides, 'gamma_V_bar', p0.gamma_V_bar);
    rows(k).high_branch_exists_at_0p50 = isfinite(coarse_rows.high_branch_root(1));
    rows(k).high_branch_exists_at_0p59 = isfinite(coarse_rows.high_branch_root(end));
    rows(k).high_branch_s_at_0p50 = coarse_rows.high_branch_root(1);
    rows(k).high_branch_s_at_0p53 = sample_high_branch(coarse_rows, 0.53);
    rows(k).coarse_last_good_phi = phi_at(last_good_idx, coarse_rows);
    rows(k).coarse_first_bad_phi = phi_at(first_bad_idx, coarse_rows);
    rows(k).fine_last_good_phi = fine_lo;
    rows(k).fine_first_bad_phi = fine_hi;
    rows(k).coarse_file = string([coarse_name '.csv']);
    rows(k).fine_file = string(fine_name);
end

summary = struct2table(rows);
writetable(summary, fullfile(out_dir, 'phi_supply_sensitivity_summary.csv'));
write_text_summary(fullfile(out_dir, 'phi_supply_sensitivity_summary.txt'), summary);

disp(summary);
end

function row = empty_summary_row()
row = struct( ...
    'label', "", ...
    'kappa_I_bar', NaN, ...
    'gamma_V_bar', NaN, ...
    'high_branch_exists_at_0p50', false, ...
    'high_branch_exists_at_0p59', false, ...
    'high_branch_s_at_0p50', NaN, ...
    'high_branch_s_at_0p53', NaN, ...
    'coarse_last_good_phi', NaN, ...
    'coarse_first_bad_phi', NaN, ...
    'fine_last_good_phi', NaN, ...
    'fine_first_bad_phi', NaN, ...
    'coarse_file', "", ...
    'fine_file', "");
end

function value = get_override_or_default(overrides, field, default_value)
if isfield(overrides, field)
    value = overrides.(field);
else
    value = default_value;
end
end

function value = phi_at(idx, rows)
if isempty(idx)
    value = NaN;
else
    value = rows.phi(idx);
end
end

function value = sample_high_branch(rows, phi_target)
idx = find(abs(rows.phi - phi_target) < 1e-10, 1, 'first');
if isempty(idx)
    value = NaN;
else
    value = rows.high_branch_root(idx);
end
end

function write_text_summary(path, summary)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not create %s.', path);
cleanup_obj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, 'PHI SUPPLY SENSITIVITY SUMMARY\n');
fprintf(fid, '=============================\n\n');
for k = 1:height(summary)
    fprintf(fid, '%s\n', summary.label{k});
    fprintf(fid, '  kappa_I_bar:          %.6f\n', summary.kappa_I_bar(k));
    fprintf(fid, '  gamma_V_bar:          %.6f\n', summary.gamma_V_bar(k));
    fprintf(fid, '  High-branch s at 0.50 %.6f\n', summary.high_branch_s_at_0p50(k));
    fprintf(fid, '  High-branch s at 0.53 %.6f\n', summary.high_branch_s_at_0p53(k));
    fprintf(fid, '  Coarse last good phi  %.3f\n', summary.coarse_last_good_phi(k));
    fprintf(fid, '  Coarse first bad phi  %.3f\n', summary.coarse_first_bad_phi(k));
    fprintf(fid, '  Fine last good phi    %.3f\n', summary.fine_last_good_phi(k));
    fprintf(fid, '  Fine first bad phi    %.3f\n', summary.fine_first_bad_phi(k));
    fprintf(fid, '  Coarse file           %s\n', summary.coarse_file{k});
    fprintf(fid, '  Fine file             %s\n\n', summary.fine_file{k});
end
end
