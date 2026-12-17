function validate_setup()
%VALIDATE_SETUP Check the inputs needed by the selected workflow.
cfg = openresearch_config();
if cfg.rebuild
    files = string({cfg.dailyDischargeMat,cfg.windFile,cfg.seaShapefile,cfg.riverShapefile});
    for b = ["maken","kolyma","lena","yenisei","ob"]
        files(end+1) = fullfile(cfg.basinRoot,b,b+".mat");
    end
    assert(isfolder(cfg.topazDir) && isfolder(cfg.esaDir), ...
        'Missing TOPAZ4 or ESA CCI input directory. See DATA.md.');
    for f = ["m_proj","m_grid","m_coast","m_etopo2","shaperead"]
        assert(~isempty(which(f)),'Install the map dependencies in DATA.md. Missing %s.',f);
    end
else
    inputs = ["Figure1.fig","Figure2.fig","Figure3.fig","Figure9.fig","Figure10.fig", ...
        "Figure2.mat","Figure3.mat","Figure4.mat","ShelfMonthly.mat", ...
        "Budget.mat","Figure12.mat","FigureA1.mat","FigureA2.mat"];
    files = fullfile(cfg.processedRoot,inputs);
end
missing = files(~isfile(files));
if ~isempty(missing)
    error('Missing inputs. See DATA.md.\n%s',strjoin(missing,newline));
end
fprintf('Required files found. Writing results to %s\n',cfg.outputRoot);
end
