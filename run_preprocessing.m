function run_preprocessing()
%RUN_PREPROCESSING Rebuild all derived products in a separate output tree.
cfg = openresearch_config();
vars = {'ARCTIC_REBUILD','ARCTIC_PROCESSED_ROOT','OPENRESEARCH_OUTPUT_ROOT'};
previous = cellfun(@getenv,vars,'UniformOutput',false);
cleanup = onCleanup(@() restoreSettings(vars,previous));
root = fullfile(cfg.outputRoot,'rebuild');
setenv('ARCTIC_REBUILD','1');
setenv('ARCTIC_PROCESSED_ROOT',fullfile(root,'processed'));
setenv('OPENRESEARCH_OUTPUT_ROOT',fullfile(root,'results'));
run_figures();
end

function restoreSettings(names,values)
for i=1:numel(names)
    setenv(names{i},values{i});
end
end
