function T = Figure8_SeptemberTimingSensitivity()
% Figure 8. September timing sensitivity from ArcticGRO and TOPAZ4B.
% T = Figure8_SeptemberTimingSensitivity() returns the 24 September rows.
% Uses the same year bootstrap as Figure 7.

%% Recompute from the study data using the same analysis as Figure 7
initialRng = rng;
restoreRng = onCleanup(@() rng(initialRng));
D = loadShelfData();

%% Display settings
outcomes = ["SSS","FWV01","HSI15"];
titles = {'(a) September SSS','(b) September FWV','(c) September HSI'};
units = {'PSU per Timing IQR','km^{3} per Timing IQR','10^{-4}/s^{2} per Timing IQR'};
scale = [1 1 1e4];
colors = [48 107 149; 200 113 76; 100 150 135; 151 128 171]/255;
thresholds = [5 10];
offsets = [-0.15 0.15];
markers = {'o','s'};
font = 'Arial';

%% Select September and convert only the display columns to plotting units
T = D.SUMMARY_TIMING(D.SUMMARY_TIMING.Month=="September" & ...
    ismember(D.SUMMARY_TIMING.QMatchPercent,thresholds) & ...
    ismember(D.SUMMARY_TIMING.Outcome,outcomes),:);
nSystems = numel(D.SYSTEMS);
assert(height(T)==nSystems*numel(outcomes)*numel(thresholds), ...
    'Expected one September row per system, outcome and threshold.');
[~,outcomeIndex] = ismember(T.Outcome,outcomes);
displayScale = reshape(scale(outcomeIndex),[],1);
T.DisplayEstimate = T.Effect_perTimingIQR.*displayScale;
T.DisplayCI95Low = T.CI95Low.*displayScale;
T.DisplayCI95High = T.CI95High.*displayScale;
T.DisplayUnits = reshape(string(units(outcomeIndex)),[],1);
T = sortrows(T,{'SystemIndex','Outcome','QMatchPercent'});

fig = figure('Color','w','Units','centimeters', ...
    'Position',[1 1 24 9.4]);
left = [0.166 0.438 0.707];
bottom = 0.19;
heightAxes = 0.67;
widthAxes = 0.211;

for iv = 1:numel(outcomes)
    rows = T(T.Outcome==outcomes(iv),:);
    ax = axes('Parent',fig,'Position',[left(iv) bottom widthAxes heightAxes]);
    hold(ax,'on');

    bounds = [rows.DisplayEstimate; rows.DisplayCI95Low; rows.DisplayCI95High; 0];
    lim = max(abs(bounds),[],'omitnan')*1.10;
    if lim==0, lim=1; end

    set(ax,'YDir','reverse','YLim',[0.04 nSystems+0.55], ...
        'YTick',1:nSystems,'XLim',[-lim lim],'FontName',font,'FontSize',9, ...
        'LineWidth',0.75,'TickDir','out','Box','on','XGrid','on','GridAlpha',0.12);
    if iv==1
        ax.YTickLabel = D.SYSTEMS;
        ax.FontWeight = 'bold';
    else
        ax.YTickLabel = [];
        ax.FontWeight = 'bold';
    end
    title(ax,titles{iv},'FontName',font,'FontSize',11,'FontWeight','bold');
    xlabel(ax,units{iv},'FontName',font,'FontSize',9);
    xline(ax,0,'--','Color',[0.5 0.5 0.5],'LineWidth',0.8,'HandleVisibility','off');

    labels = axes('Parent',fig,'Position',[left(iv)+widthAxes+0.005 bottom 0.060 heightAxes], ...
        'Visible','off','YDir','reverse','YLim',ax.YLim,'XLim',[0 1]);
    text(labels,0.45,0.61,'Estimate','HorizontalAlignment','center', ...
        'FontName',font,'FontSize',8,'FontWeight','bold');

    for is = 1:nSystems
        if is<nSystems
            yline(ax,is+0.5,'Color',[0.88 0.88 0.88],'HandleVisibility','off');
        end
        c = colors(is,:);
        for it = 1:numel(thresholds)
            r = rows(rows.SystemIndex==is & rows.QMatchPercent==thresholds(it),:);
            assert(isscalar(r.DisplayEstimate),'Missing or duplicated September estimate.');
            y = is+offsets(it);
            drawInterval(ax,r.DisplayCI95Low,r.DisplayCI95High,y,c);
            face = c;
            weight = 'bold';
            if it==2
                face = [1 1 1];
                weight = 'normal';
            end
            plot(ax,r.DisplayEstimate,y,markers{it},'MarkerSize',6.7, ...
                'MarkerFaceColor',face,'MarkerEdgeColor',c,'LineWidth',1.2);
            text(labels,0.82,y,sprintf('%+.2f',r.DisplayEstimate), ...
                'HorizontalAlignment','right','FontName',font,'FontSize',9, ...
                'FontWeight',weight,'Color',c);
        end
    end
    if iv==2
        ink = [0.18 0.21 0.24];
        filled = plot(ax,NaN,NaN,'o','MarkerFaceColor',ink,'MarkerEdgeColor',ink);
        open = plot(ax,NaN,NaN,'s','MarkerFaceColor','w','MarkerEdgeColor',ink);
        key = legend(ax,[filled open],{'5% Q match','10% Q match'}, ...
            'Location','north','Orientation','horizontal','Box','off', ...
            'FontName',font,'FontSize',7.2);
        key.AutoUpdate = 'off';
    end
end

%% Export
cfg = openresearch_config();
writetable(T,fullfile(cfg.outputRoot,'Figure8_SeptemberTimingSensitivity.csv'));
exportPaperPng(fig, mfilename);
end

%% Local functions
function drawInterval(ax,lo,hi,y,c)
if all(isfinite([lo hi]))
    cap = 0.044;
    pale = 0.19+0.81*c;
    plot(ax,[lo hi],[y y],'-','Color',pale,'LineWidth',1.15,'HandleVisibility','off');
    plot(ax,[lo lo NaN hi hi],[y-cap y+cap NaN y-cap y+cap],'-', ...
        'Color',pale,'LineWidth',0.85,'HandleVisibility','off');
end
end
