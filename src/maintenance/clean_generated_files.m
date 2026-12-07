%% clean_generated_files.m — Remove Dynare build artifacts from interim/.
%  Maintenance utility; not part of the canonical replication run.
%  run_dynare_model.m performs the same cleanup automatically before each solve.
%
%  Inputs:  none. Outputs: none returned; deletes files/folders under interim/.
%  Paper exhibit: none; maintenance utility only.

cfg = params();
interim_dir = cfg.runtime.interim_dir;

targets = { ...
    fullfile(interim_dir, '+housing_search'), ...
    fullfile(interim_dir, 'housing_search'), ...
    fullfile(interim_dir, 'housing_search.log'), ...
    fullfile(interim_dir, 'housing_search.m'), ...
    fullfile(interim_dir, 'housing_search_static.m'), ...
    fullfile(interim_dir, 'housing_search_dynamic.m')};

for i = 1:numel(targets)
    target = targets{i};
    if isfolder(target)
        rmdir(target, 's');
        fprintf('Removed folder: %s\n', target);
    elseif isfile(target)
        delete(target);
        fprintf('Removed file: %s\n', target);
    end
end
