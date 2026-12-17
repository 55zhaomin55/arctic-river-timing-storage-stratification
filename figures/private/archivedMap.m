function fig = archivedMap(id)
% Open the projected map with the same layers as the raw-data workflow.
cfg = openresearch_config();
fig = openfig(fullfile(cfg.processedRoot,[id '.fig']),'new','invisible');
fig.Visible = get(groot,'defaultFigureVisible');
end
