function Figure4_HydrographTimingRedistribution()
% Figure 4: Hydrograph timing and runoff redistribution.

cfg = openresearch_config();
inputFile = fullfile(cfg.processedRoot,'Figure4.mat');
%% 2. SETTINGS
YEARS = (2010:2023)';
NY = numel(YEARS);

MONTHS = 5:8;                         % May-August
MONTH_LABELS = {'May','June','July','August'};
DAYS_PER_MONTH = 365.25/12;           % 30.4375 days; used consistently

MATCH_Q_5  = 0.05;                    % Primary cohort
MATCH_Q_10 = 0.10;                    % Sensitivity cohort
MAX_YEAR_GAP = 10;
% Largest monthly runoff-share redistribution among pairs within 1.2%
% seasonal volume mismatch, with a visibly separated timing centroid.
EXAMPLE_BASIN = "Kara";
EXAMPLE_YEARS = [2011 2021];

% Original six-river order in discharge.mat:
% 1 Mackenzie, 2 Yukon, 3 Kolyma, 4 Lena, 5 Yenisei, 6 Ob.
GROUPS = {1,3,4,[5 6]};
SYSTEMS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
           'Lena-Laptev','Ob-Yenisei-Kara'};
SHORT   = {'Mackenzie','Kolyma','Lena','Kara'};

% Palette
COL = [ ...
     48 107 149; ...
    200 113  76; ...
    100 150 135; ...
    151 128 171]/255;
INK  = [43 52 61]/255;
MUTED = [99 112 123]/255;
GRID = [220 225 228]/255;
LIGHT = [244 246 247]/255;

fprintf('\n============================================================\n');
fprintf('FIGURE 4 | HYDROGRAPH TIMING AND MONTHLY RUNOFF REDISTRIBUTION\n');
fprintf('============================================================\n');
if cfg.rebuild
    RIVER_FILE = cfg.dailyDischargeMat;
    assert(isfile(RIVER_FILE), ...
        'Original ArcticGRO daily discharge file not found:\n%s',RIVER_FILE);

    fprintf('Original ArcticGRO daily source:\n%s\n',RIVER_FILE);

    %% 3. READ ORIGINAL DAILY ARCTICGRO DISCHARGE
    D = load(RIVER_FILE,'date','discharge','river_names','flag_code');
    assert(all(isfield(D,{'date','discharge','river_names'})), ...
        'discharge.mat must contain date, discharge and river_names.');
    assert(size(D.discharge,2)==6 && size(D.discharge,1)==numel(D.date), ...
        'Unexpected ArcticGRO daily discharge dimensions.');

    riverNames = lower(strtrim(string(D.river_names(:))));
    expectedNames = lower(["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"]);
    assert(isequal(riverNames,expectedNames), ...
        ['ArcticGRO river order differs from the audited six-river order. ' ...
         'Do not remap river columns silently.']);

    dateDaily = dateshift(datetime(double(D.date(:)),'ConvertFrom','datenum'), ...
        'start','day');
    assert(all(diff(dateDaily)>days(0)), ...
        'Daily dates are not strictly increasing or contain duplicates.');

    if any(diff(dateDaily)~=days(1))
        warning(['The daily ArcticGRO date sequence contains gaps. ' ...
                 'Incomplete calendar months will be excluded.']);
    end

    dailyQ = double(D.discharge);
    validDailyQ = isfinite(dailyQ) & dailyQ>=0;

    % Monthly volume for all six rivers.
    monthlyVolume   = nan(NY,12,6);
    monthlyCoverage = zeros(NY,12,6);
    for iy = 1:NY
        yr = YEARS(iy);
        for im = 1:12
            inMonth = year(dateDaily)==yr & month(dateDaily)==im;
            expectedDays = eomday(yr,im);
            if ~any(inMonth), continue; end

            validCount = sum(validDailyQ(inMonth,:),1);
            monthlyCoverage(iy,im,:) = reshape(validCount/expectedDays,1,1,6);

            % Only use complete calendar months with all daily values present.
            if nnz(inMonth)==expectedDays
                for ir = 1:6
                    if all(validDailyQ(inMonth,ir))
                        monthlyVolume(iy,im,ir) = sum(dailyQ(inMonth,ir))*86400/1e9; % km^3
                    end
                end
            end
        end
    end

    %% 4. AGGREGATE INTO FOUR SHELF SYSTEMS
    MONTHLY_Q = nan(NY,4,4);               % year x month x system, km^3
    for s = 1:4
        for iy = 1:NY
            v = reshape(double(monthlyVolume(iy,MONTHS,GROUPS{s})),4,[]);
            c = reshape(double(monthlyCoverage(iy,MONTHS,GROUPS{s})),4,[]);

            if any(~isfinite(v(:))) || any(v(:)<0) || any(~isfinite(c(:))) || any(c(:)<1-1e-6)
                continue;
            end

            monthlySystemQ = sum(v,2);
            MONTHLY_Q(iy,:,s) = monthlySystemQ(:)';
        end
    end
    save(inputFile,'MONTHLY_Q','YEARS','MONTHS','SYSTEMS');
else
    data = load(inputFile);
    assert(isequal(data.YEARS,YEARS) && isequal(data.MONTHS,MONTHS) && ...
        isequal(data.SYSTEMS,SYSTEMS),'Rebuild after changing the study period or systems.');
    MONTHLY_Q = data.MONTHLY_Q;
end

Q = nan(NY,4);
SHARE = nan(NY,4,4);                   % year x month x system, fraction
CENTROID = nan(NY,4);                  % May=1 ... Aug=4
EARLY_SHARE = nan(NY,4);               % May+June
LATE_SHARE = nan(NY,4);                % July+August

for s = 1:4
    for iy = 1:NY
        monthlySystemQ = reshape(MONTHLY_Q(iy,:,s),4,1);
        seasonalQ = sum(monthlySystemQ);
        if ~isfinite(seasonalQ) || seasonalQ<=0
            continue;
        end

        f = monthlySystemQ/seasonalQ;
        Q(iy,s) = seasonalQ;
        SHARE(iy,:,s) = f(:)';
        CENTROID(iy,s) = sum((1:4)'.*f);
        EARLY_SHARE(iy,s) = sum(f(1:2));
        LATE_SHARE(iy,s) = sum(f(3:4));
    end
    fprintf('%-24s valid Q years = %d/%d\n',SYSTEMS{s},nnz(isfinite(Q(:,s))),NY);
end

assert(all(sum(isfinite(Q),1)>0), ...
    'At least one river-shelf system has no valid May-August Q years.');

% Timing in days relative to 1 May. 0 d ~ 1 May.
CENTROID_DAYS = (CENTROID - 1)*DAYS_PER_MONTH;

%% 5. BUILD Q-MATCHED PAIRS
PAIR5  = buildTimingPairs(YEARS,SYSTEMS,Q,SHARE,CENTROID,MATCH_Q_5,MAX_YEAR_GAP);
PAIR10 = buildTimingPairs(YEARS,SYSTEMS,Q,SHARE,CENTROID,MATCH_Q_10,MAX_YEAR_GAP);
assert(height(PAIR5)>0,'No 5%% Q-matched pairs were found.');
assert(height(PAIR10)>0,'No 10%% Q-matched pairs were found.');

fprintf('\nQ-matched pairs:\n');
for s = 1:4
    fprintf('%-24s 5%%: %2d pairs | 10%%: %2d pairs\n', ...
        SYSTEMS{s},nnz(PAIR5.SystemIndex==s),nnz(PAIR10.SystemIndex==s));
end

%% 6. SELECT ILLUSTRATIVE MATCHED PAIR FOR PANEL (a)
exampleSystem = find(strcmp(SHORT,EXAMPLE_BASIN),1);
exampleYears = sort([PAIR5.Year_EarlierTiming PAIR5.Year_LaterTiming],2);
SelectedPair = PAIR5(PAIR5.SystemIndex==exampleSystem & ...
    all(exampleYears==EXAMPLE_YEARS,2),:);
assert(height(SelectedPair)==1, ...
    'The selected %s year pair is missing from the 5%% matched cohort.',EXAMPLE_BASIN);

selectedSystem = SelectedPair.SystemIndex(1);
selectedEarlierYear = SelectedPair.Year_EarlierTiming(1);
selectedLaterYear   = SelectedPair.Year_LaterTiming(1);
iyEarlier = find(YEARS==selectedEarlierYear,1);
iyLater   = find(YEARS==selectedLaterYear,1);
assert(~isempty(iyEarlier) && ~isempty(iyLater), ...
    'Selected illustrative years are outside the annual data range.');

selectedQEarlierMonthly = reshape(MONTHLY_Q(iyEarlier,:,selectedSystem),1,4);
selectedQLaterMonthly   = reshape(MONTHLY_Q(iyLater,:,selectedSystem),1,4);
selectedQEarlierTotal = sum(selectedQEarlierMonthly);
selectedQLaterTotal   = sum(selectedQLaterMonthly);
selectedQMismatchPct  = 100*SelectedPair.RelQDiff(1);
selectedCentroidEarlier = SelectedPair.Centroid_EarlierTiming(1);
selectedCentroidLater   = SelectedPair.Centroid_LaterTiming(1);
selectedDeltaCentroid   = SelectedPair.DeltaCentroid_months(1);
selectedCentroidEarlierDays = (selectedCentroidEarlier-1)*DAYS_PER_MONTH;
selectedCentroidLaterDays   = (selectedCentroidLater-1)*DAYS_PER_MONTH;
selectedDeltaCentroidDays   = selectedDeltaCentroid*DAYS_PER_MONTH;
fprintf('Example: %s %d–%d, Q mismatch %.2f%%, timing difference %.2f days.\n', ...
    EXAMPLE_BASIN,EXAMPLE_YEARS(1),EXAMPLE_YEARS(2),selectedQMismatchPct,selectedDeltaCentroidDays);
fprintf('Earlier monthly runoff (km3): %.2f %.2f %.2f %.2f\n',selectedQEarlierMonthly);
fprintf('Later monthly runoff (km3): %.2f %.2f %.2f %.2f\n',selectedQLaterMonthly);

%% 7. SYSTEM SUMMARIES FOR PANELS (b) AND (c)
% (b) Monthly redistribution heatmap (5% cohort).
monthlyMedian = nan(4,4);
for s = 1:4
    Ts = PAIR5(PAIR5.SystemIndex==s,:);
    monthlyMedian(s,1) = medianLocal(Ts.DeltaShare_May_pp);
    monthlyMedian(s,2) = medianLocal(Ts.DeltaShare_June_pp);
    monthlyMedian(s,3) = medianLocal(Ts.DeltaShare_July_pp);
    monthlyMedian(s,4) = medianLocal(Ts.DeltaShare_August_pp);
end
maxHeat = max(abs(monthlyMedian(:)),[],'omitnan');
if isempty(maxHeat) || ~isfinite(maxHeat) || maxHeat==0, maxHeat = 1; end
heatLimit = max(1, ceil(maxHeat*2)/2);

% (c) Timing-centroid variability (days) for years participating in each cohort.
TTiming = summarizeTimingVariability(PAIR5,PAIR10,YEARS,CENTROID_DAYS,SYSTEMS,SHORT);

writetable(PAIR5,fullfile(cfg.outputRoot,'Figure4_pairs5.csv'));
writetable(PAIR10,fullfile(cfg.outputRoot,'Figure4_pairs10.csv'));
writetable(TTiming,fullfile(cfg.outputRoot,'Figure4_timing.csv'));

%% 8. CREATE FIGURE
fig = figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[1.5 1.5 24.0 16.4]);

% Layout: a full-width hydrograph above two aligned panels.
axHydro  = axes('Parent',fig,'Position',[0.19 0.585 0.76 0.345]);
axHeat   = axes('Parent',fig,'Position',[0.19 0.155 0.32 0.35]);
axTiming = axes('Parent',fig,'Position',[0.557 0.155 0.393 0.35]);

%% 8A. PANEL (a): ILLUSTRATIVE HYDROGRAPHS WITH CENTROIDS MARKED DIRECTLY
hold(axHydro,'on');
box(axHydro,'off');
grid(axHydro,'on');
set(axHydro,'GridColor',GRID,'GridAlpha',0.55,'MinorGridAlpha',0.22, ...
    'FontName','Arial','FontSize',9.0,'LineWidth',0.9,'TickDir','out', ...
    'XColor',INK,'YColor',INK,'Layer','top');

hEarlier = plot(axHydro,1:4,selectedQEarlierMonthly,'-o', ...
    'Color',COL(1,:),'LineWidth',2.2,'MarkerSize',7.0, ...
    'MarkerFaceColor',COL(1,:),'MarkerEdgeColor','w');
hLater = plot(axHydro,1:4,selectedQLaterMonthly,'--s', ...
    'Color',COL(2,:),'LineWidth',2.2,'MarkerSize',7.0, ...
    'MarkerFaceColor',COL(2,:),'MarkerEdgeColor','w');

maxMonthly = max([selectedQEarlierMonthly selectedQLaterMonthly],[],'omitnan');
if ~isfinite(maxMonthly) || maxMonthly<=0, maxMonthly = 1; end
yTop = maxMonthly*1.51;
ylim(axHydro,[0 yTop]);
xlim(axHydro,[0.85 4.15]);
set(axHydro,'XTick',1:4,'XTickLabel',MONTH_LABELS);
ylabel(axHydro,'Monthly runoff volume (km^3)','FontName','Arial','FontSize',8.8);

title(axHydro,'(a) Matched hydrographs and timing centroids', ...
    'FontName','Arial','FontSize',10.6,'FontWeight','bold','Color',INK);

% Centroid markers and vertical guides.
xline(axHydro,selectedCentroidEarlier,':','Color',COL(1,:),'LineWidth',1.4,'HandleVisibility','off');
xline(axHydro,selectedCentroidLater,  ':','Color',COL(2,:),'LineWidth',1.4,'HandleVisibility','off');

% Place centroid labels close to the guide lines.
yCentLabel1 = yTop*0.88;
yCentLabel2 = yTop*0.925;
plot(axHydro,selectedCentroidEarlier,yCentLabel1,'v', ...
    'MarkerSize',7.5,'MarkerFaceColor',COL(1,:),'MarkerEdgeColor','w','HandleVisibility','off');
plot(axHydro,selectedCentroidLater,yCentLabel1,'v', ...
    'MarkerSize',7.5,'MarkerFaceColor',COL(2,:),'MarkerEdgeColor','w','HandleVisibility','off');
text(axHydro,selectedCentroidEarlier-0.04,yCentLabel2, ...
    sprintf('C_t = %.1f d',selectedCentroidEarlierDays), ...
    'HorizontalAlignment','right','VerticalAlignment','bottom', ...
    'FontName','Arial','FontSize',8.4,'Color',COL(1,:),'FontWeight','bold');
text(axHydro,selectedCentroidLater+0.04,yCentLabel2, ...
    sprintf('C_t = %.1f d',selectedCentroidLaterDays), ...
    'HorizontalAlignment','left','VerticalAlignment','bottom', ...
    'FontName','Arial','FontSize',8.4,'Color',COL(2,:),'FontWeight','bold');

% Delta Ct arrow between the two centroid positions.
yArrow = yTop*0.79;
drawDoubleArrow(axHydro,selectedCentroidEarlier,selectedCentroidLater,yArrow,INK,0.06,1.05);
text(axHydro,mean([selectedCentroidEarlier selectedCentroidLater]), ...
    yArrow + 0.004*yTop, ...
    sprintf('\\Delta C_t = %.1f d',selectedDeltaCentroidDays), ...
    'HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'FontName','Arial','FontSize',8.7,'Color',INK,'FontWeight','bold', ...
    'Interpreter','tex');

% Compact Q mismatch note.
text(axHydro,0.015,0.855,sprintf('%s | Q mismatch = %.2f%%',SYSTEMS{selectedSystem},selectedQMismatchPct), ...
    'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
    'FontName','Arial','FontSize',8.0,'Color',MUTED,'FontWeight','bold');

lgHydro = legend(axHydro,[hEarlier hLater], ...
    {sprintf('Earlier timing (%d; Q_{May-Aug}=%.1f km^3)',selectedEarlierYear,selectedQEarlierTotal), ...
     sprintf('Later timing (%d; Q_{May-Aug}=%.1f km^3)',selectedLaterYear,selectedQLaterTotal)}, ...
    'Location','northeast','Box','off','FontName','Arial','FontSize',8.0);
set(lgHydro,'Interpreter','tex');

%% 8B. PANEL (b): MONTHLY RUNOFF-SHARE REDISTRIBUTION HEATMAP
imagesc(axHeat,1:4,1:4,monthlyMedian);
set(axHeat,'YDir','reverse');
colormap(axHeat,blueWhiteOrange(257));
caxis(axHeat,[-heatLimit heatLimit]);
set(axHeat,'XLim',[0.5 4.5],'YLim',[0.5 4.5], ...
    'XTick',1:4,'XTickLabel',MONTH_LABELS, ...
    'YTick',1:4,'YTickLabel',SYSTEMS, ...
    'FontName','Arial','FontSize',8.5, ...
    'TickDir','out','LineWidth',0.9, ...
    'XColor',INK,'YColor',INK,'Layer','top');
hold(axHeat,'on');
box(axHeat,'on');

for xx = 0.5:1:4.5
    plot(axHeat,[xx xx],[0.5 4.5],'-','Color',[1 1 1]*0.96,'LineWidth',1.0,'HandleVisibility','off');
end
for yy = 0.5:1:4.5
    plot(axHeat,[0.5 4.5],[yy yy],'-','Color',[1 1 1]*0.96,'LineWidth',1.0,'HandleVisibility','off');
end
plot(axHeat,[2.5 2.5],[0.5 4.5],'--','Color',INK,'LineWidth',1.0,'HandleVisibility','off');

for srow = 1:4
    for im = 1:4
        v = monthlyMedian(srow,im);
        if ~isfinite(v)
            label = 'n/a'; txtColor = INK;
        else
            label = sprintf('%+.1f',v);
            if abs(v)>=0.58*heatLimit
                txtColor = [1 1 1];
            else
                txtColor = INK;
            end
        end
        text(axHeat,im,srow,label, ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontName','Arial','FontSize',8.6,'FontWeight','bold','Color',txtColor);
    end
end

title(axHeat,'(b) Monthly runoff share', ...
    'FontName','Arial','FontSize',10.4,'FontWeight','bold','Color',INK);

axHeatPos = axHeat.Position;
cbHeat = colorbar(axHeat,'southoutside');
axHeat.Position = axHeatPos;
cbHeat.Units = 'normalized';
cbHeat.Position = [axHeatPos(1)+0.04, axHeatPos(2)-0.073, axHeatPos(3)-0.08, 0.0175];
cbHeat.FontName = 'Arial'; cbHeat.FontSize = 7.5; cbHeat.TickDirection = 'out'; cbHeat.Box = 'off';
cbHeat.Ticks = [-heatLimit 0 heatLimit];
cbHeat.Label.String = 'Later minus earlier share (pp)';
cbHeat.Label.FontName = 'Arial'; cbHeat.Label.FontSize = 7.8;

%% 8C. PANEL (c): TIMING QUANTIFICATION / REFERENCE TIMING VARIABILITY
hold(axTiming,'on'); box(axTiming,'off'); grid(axTiming,'on');
set(axTiming,'GridColor',GRID,'GridAlpha',0.55,'MinorGridAlpha',0.22, ...
    'FontName','Arial','FontSize',8.3,'LineWidth',0.9,'TickDir','out', ...
    'XColor',INK,'YColor',INK,'Layer','top');

allTimingVals = [];
for s = 1:4
    % 5% cohort
    y5 = s-0.11;
    if isfinite(TTiming.Q25_days_5(s))
        plot(axTiming,[TTiming.Q25_days_5(s) TTiming.Q75_days_5(s)],[y5 y5],'-','Color',COL(s,:),'LineWidth',1.8);
        plot(axTiming,[TTiming.Q25_days_5(s) TTiming.Q25_days_5(s)],[y5-0.055 y5+0.055],'-','Color',COL(s,:),'LineWidth',1.0);
        plot(axTiming,[TTiming.Q75_days_5(s) TTiming.Q75_days_5(s)],[y5-0.055 y5+0.055],'-','Color',COL(s,:),'LineWidth',1.0);
        scatter(axTiming,TTiming.Median_days_5(s),y5,52,'o','filled', ...
            'MarkerFaceColor',COL(s,:),'MarkerEdgeColor','w','LineWidth',0.6);
        allTimingVals = [allTimingVals; TTiming.Q25_days_5(s); TTiming.Q75_days_5(s)]; %#ok<AGROW>
    end

    % 10% cohort
    y10 = s+0.11;
    if isfinite(TTiming.Q25_days_10(s))
        plot(axTiming,[TTiming.Q25_days_10(s) TTiming.Q75_days_10(s)],[y10 y10],'--','Color',COL(s,:),'LineWidth',1.25);
        plot(axTiming,[TTiming.Q25_days_10(s) TTiming.Q25_days_10(s)],[y10-0.055 y10+0.055],'--','Color',COL(s,:),'LineWidth',0.9);
        plot(axTiming,[TTiming.Q75_days_10(s) TTiming.Q75_days_10(s)],[y10-0.055 y10+0.055],'--','Color',COL(s,:),'LineWidth',0.9);
        scatter(axTiming,TTiming.Median_days_10(s),y10,48,'s', ...
            'MarkerFaceColor','w','MarkerEdgeColor',COL(s,:),'LineWidth',1.15);
        allTimingVals = [allTimingVals; TTiming.Q25_days_10(s); TTiming.Q75_days_10(s)]; %#ok<AGROW>
    end
end

xMinT = floor(min(allTimingVals,[],'omitnan')/5)*5 - 5;
xMaxT = ceil(max(allTimingVals,[],'omitnan')/5)*5 + 12;
if ~isfinite(xMinT) || ~isfinite(xMaxT)
    xMinT = 0; xMaxT = 100;
end

set(axTiming,'YLim',[0.5 4.5],'YDir','reverse', ...
    'YTick',1:4,'YTickLabel',{}, ...
    'XLim',[xMinT xMaxT]);

% Reference IQR labels for 5% cohort on the right side.
for s = 1:4
    txt = sprintf('IQR = %.1f d',TTiming.IQR_days_5(s));
    text(axTiming,xMaxT-0.5,s-0.11,txt, ...
        'HorizontalAlignment','right','VerticalAlignment','middle', ...
        'FontName','Arial','FontSize',7.7,'Color',COL(s,:),'FontWeight','bold');
end

xlabel(axTiming,'Timing centroid relative to 1 May (days)','FontName','Arial','FontSize',8.4);
title(axTiming,'(c) Timing centroids', ...
    'FontName','Arial','FontSize',10.4,'FontWeight','bold','Color',INK);

h5t = scatter(axTiming,nan,nan,48,'o','filled','MarkerFaceColor',INK,'MarkerEdgeColor','w');
h10t = scatter(axTiming,nan,nan,46,'s','MarkerFaceColor','w','MarkerEdgeColor',INK,'LineWidth',1.0);
timingPosition = axTiming.Position;
matchLegend = legend(axTiming,[h5t h10t],{'5% Q match','10% Q match'}, ...
    'Orientation','horizontal','Box','off', ...
    'FontName','Arial','FontSize',7.4);
matchLegend.Units = 'normalized';
matchLegend.Position = [0.64 0.032 0.23 0.035];
axTiming.Position = timingPosition;

%% Export
exportPaperPng(fig, mfilename);
end

%% Local functions
function T = buildTimingPairs(years,systems,Q,share,centroid,threshold,maxGap)
rows = {};
for s = 1:numel(systems)
    for ia = 1:numel(years)-1
        for ib = ia+1:numel(years)
            if years(ib)-years(ia)>maxGap
                continue;
            end
            if ~all(isfinite([Q(ia,s),Q(ib,s),centroid(ia,s),centroid(ib,s)]))
                continue;
            end
            if Q(ia,s)<=0 || Q(ib,s)<=0
                continue;
            end
            relQ = abs(Q(ib,s)-Q(ia,s))/mean([Q(ia,s),Q(ib,s)]);
            if relQ>threshold
                continue;
            end
            if centroid(ia,s)<=centroid(ib,s)
                ie = ia; il = ib;
            else
                ie = ib; il = ia;
            end
            fEarly = reshape(share(ie,:,s),1,4);
            fLate  = reshape(share(il,:,s),1,4);
            if any(~isfinite([fEarly fLate]))
                continue;
            end
            deltaShare = 100*(fLate-fEarly);
            deltaEarly = sum(deltaShare(1:2));
            deltaLate  = sum(deltaShare(3:4));
            rows(end+1,:) = { ...
                s,string(systems{s}), ...
                years(ia),years(ib),abs(years(ib)-years(ia)), ...
                years(ie),years(il), ...
                Q(ia,s),Q(ib,s),relQ, ...
                Q(ie,s),Q(il,s), ...
                centroid(ie,s),centroid(il,s), ...
                centroid(il,s)-centroid(ie,s), ...
                fEarly(1),fEarly(2),fEarly(3),fEarly(4), ...
                fLate(1),fLate(2),fLate(3),fLate(4), ...
                deltaShare(1),deltaShare(2),deltaShare(3),deltaShare(4), ...
                deltaEarly,deltaLate};
        end
    end
end

names = {'SystemIndex','System','Year_FirstCalendar','Year_SecondCalendar', ...
    'YearGap','Year_EarlierTiming','Year_LaterTiming', ...
    'Q_FirstCalendar_km3','Q_SecondCalendar_km3','RelQDiff', ...
    'Q_EarlierTiming_km3','Q_LaterTiming_km3', ...
    'Centroid_EarlierTiming','Centroid_LaterTiming','DeltaCentroid_months', ...
    'ShareEarlier_May','ShareEarlier_June','ShareEarlier_July','ShareEarlier_August', ...
    'ShareLater_May','ShareLater_June','ShareLater_July','ShareLater_August', ...
    'DeltaShare_May_pp','DeltaShare_June_pp','DeltaShare_July_pp','DeltaShare_August_pp', ...
    'DeltaEarlyPhase_pp','DeltaMidsummerPhase_pp'};

if isempty(rows)
    T = table('Size',[0 numel(names)], ...
        'VariableTypes',{'double','string','double','double','double', ...
        'double','double','double','double','double','double','double', ...
        'double','double','double','double','double','double','double', ...
        'double','double','double','double','double','double','double', ...
        'double','double','double'}, ...
        'VariableNames',names);
    return;
end

c = cell(1,numel(names));
for k = 1:numel(names)
    if k==2
        c{k} = string(rows(:,k));
    else
        c{k} = cell2mat(rows(:,k));
    end
end
T = table(c{:},'VariableNames',names);
end

function T = summarizeTimingVariability(PAIR5,PAIR10,YEARS,CENTROID_DAYS,SYSTEMS,SHORT)
rows = {};
for s = 1:numel(SYSTEMS)
    T5  = PAIR5(PAIR5.SystemIndex==s,:);
    T10 = PAIR10(PAIR10.SystemIndex==s,:);

    years5 = unique([T5.Year_EarlierTiming; T5.Year_LaterTiming]);
    years10 = unique([T10.Year_EarlierTiming; T10.Year_LaterTiming]);

    [~,i5]  = ismember(years5,YEARS);
    [~,i10] = ismember(years10,YEARS);
    i5 = i5(i5>0); i10 = i10(i10>0);

    vals5  = CENTROID_DAYS(i5,s);
    vals10 = CENTROID_DAYS(i10,s);
    vals5  = vals5(isfinite(vals5));
    vals10 = vals10(isfinite(vals10));

    med5 = medianLocal(vals5); q255 = percentileLocal(vals5,25); q755 = percentileLocal(vals5,75); iqr5 = q755-q255;
    med10 = medianLocal(vals10); q2510 = percentileLocal(vals10,25); q7510 = percentileLocal(vals10,75); iqr10 = q7510-q2510;

    rows(end+1,:) = {string(SYSTEMS{s}),string(SHORT{s}),numel(vals5),numel(vals10), ...
        med5,q255,q755,iqr5,med10,q2510,q7510,iqr10}; %#ok<AGROW>
end

T = cell2table(rows,'VariableNames',{'System','ShortName','Nyears_5','Nyears_10', ...
    'Median_days_5','Q25_days_5','Q75_days_5','IQR_days_5', ...
    'Median_days_10','Q25_days_10','Q75_days_10','IQR_days_10'});
end

function q = percentileLocal(x,p)
x = sort(double(x(isfinite(x))));
if isempty(x)
    q = NaN; return;
end
if numel(x)==1
    q = x(1); return;
end
z = 1+(numel(x)-1)*p/100;
lo = floor(z); hi = ceil(z);
if lo==hi
    q = x(lo);
else
    q = x(lo)+(z-lo)*(x(hi)-x(lo));
end
end

function q = medianLocal(x)
x = double(x(isfinite(x)));
if isempty(x)
    q = NaN;
else
    q = median(x);
end
end

function cmap = blueWhiteOrange(n)
anchors = [48 107 149; 248 248 245; 200 113 76]/255;
cmap = interp1(linspace(0,1,size(anchors,1)),anchors,linspace(0,1,n)','linear');
end

function drawDoubleArrow(ax,x1,x2,y,col,headW,lw)
% Draw a simple double-headed arrow in axis data coordinates.
plot(ax,[x1 x2],[y y],'-','Color',col,'LineWidth',lw,'HandleVisibility','off');
% Left-pointing head at x1
plot(ax,[x1 x1+headW],[y y+headW*0.55],'-','Color',col,'LineWidth',lw,'HandleVisibility','off');
plot(ax,[x1 x1+headW],[y y-headW*0.55],'-','Color',col,'LineWidth',lw,'HandleVisibility','off');
% Right-pointing head at x2
plot(ax,[x2 x2-headW],[y y+headW*0.55],'-','Color',col,'LineWidth',lw,'HandleVisibility','off');
plot(ax,[x2 x2-headW],[y y-headW*0.55],'-','Color',col,'LineWidth',lw,'HandleVisibility','off');
end
