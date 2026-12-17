function cfg = openresearch_local_config()
% Copy this file to openresearch_local_config.m and edit local paths.
cfg.topazDir = '/path/to/TOPAZ4';
cfg.esaDir = '/path/to/ESA CCI';
cfg.dailyDischargeMat = '/path/to/discharge.mat';
cfg.windFile = '/path/to/data_stream-moda_stepType-avgua.nc';
cfg.basinRoot = '/path/to/basin/mat/files';
cfg.seaShapefile = '/path/to/Arctic_Marginal_Seas.shp';
cfg.riverShapefile = '/path/to/ne_10m_rivers_lake_centerlines.shp';
end
