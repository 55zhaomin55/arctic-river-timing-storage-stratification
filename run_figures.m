function run_figures(selection)
%RUN_FIGURES Use e.g. run_figures(["4","8","A2"]) for selected panels.
jobs = ["Figure1_StudyArea","Figure2_MarineSampling", ...
    "Figure3_SeptemberSSSContrasts","Figure4_HydrographTimingRedistribution", ...
    "Figure5_MonthlyOceanContrasts","Figure6_MonthlyDifferenceHeatmap", ...
    "Figure7_MonthlyTimingResponse","Figure8_SeptemberTimingSensitivity", ...
    "Figure9_SpatialSeasonalFWCComposite","Figure10_TransportAndStorage", ...
    "Figure11_SalinityAndStorage20","Figure12_Compact", ...
    "FigureA1_OuterRadiusSensitivity","FigureA2_DischargeAndSalinity", ...
    "FigureA3_SalinityAndStorage30"];
ids = extractBefore(jobs,"_");
if nargin == 0
    selected = true(size(ids));
else
    requested = "Figure" + upper(erase(lower(string(selection(:))),"figure"));
    assert(~isempty(requested) && all(ismember(requested,ids)), ...
        'Select figures 1 to 12 or A1 to A3.');
    selected = ismember(ids,requested);
end
cfg = openresearch_config();
if nargin == 0, validate_setup(); end
oldPath = path;
oldVisible = get(groot,'defaultFigureVisible');
oldRun = getenv('ARCTIC_RUN_ID');
oldRng = rng;
previousFigures = findall(groot,'Type','figure');
previousCurrent = get(groot,'CurrentFigure');
cleanup = onCleanup(@() restoreSession(oldPath,oldVisible,oldRun,oldRng, ...
    previousFigures,previousCurrent));
addpath(fullfile(cfg.repoRoot,'figures'));
set(groot,'defaultFigureVisible','off');
setenv('ARCTIC_RUN_ID',tempname);
for k = find(selected)
    fprintf('\n--- %s ---\n',char(jobs(k)));
    feval(char(jobs(k)));
    closeGenerated(previousFigures);
end
if all(selected(10:11)), write_table_a2(cfg.outputRoot); end
fprintf('\nCompleted %d figures in %s\n',nnz(selected),cfg.outputRoot);
end

function closeGenerated(previous)
current = findall(groot,'Type','figure');
delete(current(~ismember(current,previous)));
end

function restoreSession(oldPath,oldVisible,oldRun,oldRng,previous,original)
path(oldPath);
setenv('ARCTIC_RUN_ID',oldRun);
rng(oldRng);
set(groot,'defaultFigureVisible',oldVisible);
closeGenerated(previous);
if ~isempty(original) && isgraphics(original), set(groot,'CurrentFigure',original); end
end
