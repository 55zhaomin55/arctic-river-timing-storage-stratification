function cfg = openresearch_config()
%OPENRESEARCH_CONFIG Resolve portable input and output paths for this package.
% Set OPENRESEARCH_DATA_ROOT to keep large data outside the Git checkout.
% Set OPENRESEARCH_OUTPUT_ROOT to redirect reproduced figures.
% Run run_preprocessing to write a separate set of intermediate files.

repoRoot = fileparts(mfilename('fullpath'));
dataRoot = getenv('OPENRESEARCH_DATA_ROOT');
if isempty(dataRoot)
    dataRoot = fullfile(repoRoot,'data','raw');
end
outputRoot = getenv('OPENRESEARCH_OUTPUT_ROOT');
if isempty(outputRoot)
    outputRoot = fullfile(repoRoot,'outputs');
end

cfg.repoRoot = repoRoot;
cfg.dataRoot = dataRoot;
cfg.outputRoot = outputRoot;
cfg.processedRoot = fullfile(repoRoot,'data','processed');
cfg.rebuild = strcmp(getenv('ARCTIC_REBUILD'),'1');
if ~isempty(getenv('ARCTIC_PROCESSED_ROOT'))
    cfg.processedRoot = getenv('ARCTIC_PROCESSED_ROOT');
end
if ~isfolder(cfg.outputRoot), mkdir(cfg.outputRoot); end
if cfg.rebuild && ~isfolder(cfg.processedRoot), mkdir(cfg.processedRoot); end
cfg.dailyDischargeMat = fullfile(dataRoot,'ArcticGRO','discharge.mat');
cfg.topazDir = fullfile(dataRoot,'TOPAZ4');
cfg.esaDir = fullfile(dataRoot,'ESA_CCI');
cfg.windFile = fullfile(dataRoot,'wind', ...
    'data_stream-moda_stepType-avgua.nc');
cfg.basinRoot = fullfile(dataRoot,'basins');
cfg.seaShapefile = fullfile(dataRoot,'shapefiles','IHO', ...
    'Arctic_Marginal_Seas.shp');
cfg.riverShapefile = fullfile(dataRoot,'shapefiles','NaturalEarth', ...
    'ne_10m_rivers_lake_centerlines.shp');

% Optional machine-specific overrides. This file is ignored by Git.
localFile = fullfile(repoRoot,'openresearch_local_config.m');
if isfile(localFile)
    local = openresearch_local_config();
    names = fieldnames(local);
    for k = 1:numel(names)
        cfg.(names{k}) = local.(names{k});
    end
end
end
