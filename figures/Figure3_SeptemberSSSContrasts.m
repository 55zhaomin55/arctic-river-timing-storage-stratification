function Figure3_SeptemberSSSContrasts()
% Figure 3: September sea-surface salinity contrasts.

cfg = openresearch_config();
inputFile = fullfile(cfg.processedRoot,'Figure3.mat');

%% 2. FIXED ANALYSIS SETTINGS
YEARS = (2010:2023)';
NY = numel(YEARS);

MATCH_REL_Q = 0.05;
MAX_YEAR_GAP = 10;

RADIUS_KM = 450;
STABLE_FRACTION = 0.60;
MIN_SSS_PIXELS = 12;
MIN_SSS_COVERAGE = 0.45;
MIN_PAIRS_PER_PIXEL = 3;

ESA_VERSION = 'fv5.5';

% River order in the original ArcticGRO daily MAT:
% 1 Mackenzie, 2 Yukon, 3 Kolyma, 4 Lena, 5 Yenisei, 6 Ob.
% The four study systems are Mackenzie, Kolyma, Lena, and Yenisei+Ob.
GROUPS = {1,3,4,[5 6]};

SYSTEMS = { ...
    'Mackenzie-Beaufort', ...
    'Kolyma-East Siberian', ...
    'Lena-Laptev', ...
    'Ob-Yenisei-Kara'};

SHORT = { ...
    'Mackenzie-Beaufort', ...
    'Kolyma-East Siberian', ...
    'Lena-Laptev', ...
    'Ob-Yenisei-Kara'};

% River-mouth coordinates: Mackenzie, Kolyma, Lena, Yenisei, Ob.
MOUTH_LON = [-136.5 160 130 80 70];
MOUTH_LAT = [69.5 70 72 73 73];

% Map centres: one for each river-shelf system.
MAP_CENTRE_LON = [-136.5 160 130 75];
MAP_CENTRE_LAT = [71.0 72.0 74.0 74.0];
SEA_LABELS = {'Beaufort Sea','East Siberian Sea', ...
              'Laptev Sea','Kara Sea'};

% Consistent restrained palette.
COL = [ ...
     48 107 149; ...
    200 113  76; ...
    100 150 135; ...
    151 128 171]/255;

INK = [43 52 61]/255;
MUTED = [99 112 123]/255;
OCEAN = [236 245 250]/255;
LAND = [247 246 243]/255;
COAST = [124 139 148]/255;
MOUTH_COLOR = [0.78 0.30 0.23];

fprintf('\n============================================================\n');
fprintf('FIGURE 3 | SEPTEMBER SSS CONTRASTS UNDER MATCHED SEASONAL Q\n');
fprintf('============================================================\n');
if cfg.rebuild
    RIVER_FILE = cfg.dailyDischargeMat;
    ESA_DIR = cfg.esaDir;
    BASIN_ROOT = cfg.basinRoot;
    assert(isfile(RIVER_FILE), ...
        'Original ArcticGRO daily file not found: %s',RIVER_FILE);
    assert(isfolder(ESA_DIR), ...
        'ESA CCI folder not found: %s',ESA_DIR);
    assert(exist('m_proj','file')==2 && exist('m_coast','file')==2, ...
        'M_Map is required for the four spatial panels.');

    fprintf('ArcticGRO daily source: %s\n',RIVER_FILE);
    fprintf('ESA CCI source: %s (%s)\n',ESA_DIR,ESA_VERSION);

    %% 3. READ ORIGINAL ARCTICGRO DAILY DISCHARGE AND AGGREGATE MAY-AUGUST Q
    D = load(RIVER_FILE,'date','discharge','river_names');

    assert(all(isfield(D,{'date','discharge','river_names'})), ...
        'discharge.mat is missing date, discharge, or river_names.');
    assert(size(D.discharge,2)==6 && ...
           size(D.discharge,1)==numel(D.date), ...
           'Unexpected daily ArcticGRO discharge dimensions.');

    riverNames = lower(strtrim(string(D.river_names(:))));
    expectedRivers = lower(["Mackenzie";"Yukon";"Kolyma"; ...
                            "Lena";"Yenisei";"Ob"]);
    assert(isequal(riverNames,expectedRivers), ...
        'ArcticGRO river order differs from the original Figure 3 source.');

    % The original source stores date as MATLAB serial date numbers.
    dateDaily = dateshift(datetime(double(D.date(:)), ...
        'ConvertFrom','datenum'),'start','day');

    assert(all(diff(dateDaily)>days(0)), ...
        'Daily ArcticGRO dates contain duplicates or are not increasing.');

    if any(diff(dateDaily)~=days(1))
        warning(['Daily ArcticGRO date sequence contains gaps. ' ...
            'Incomplete months will be excluded from May-August Q.']);
    end

    dailyQ = double(D.discharge);
    validDailyQ = isfinite(dailyQ) & dailyQ>=0;

    monthlyQ = nan(NY,12,6);
    monthlyCoverage = zeros(NY,12,6);

    for iy = 1:NY
        yr = YEARS(iy);

        for im = 1:12
            inMonth = year(dateDaily)==yr & month(dateDaily)==im;
            expectedDays = eomday(yr,im);

            if nnz(inMonth)~=expectedDays
                continue;
            end

            for ir = 1:6
                q = dailyQ(inMonth,ir);
                ok = validDailyQ(inMonth,ir);

                monthlyCoverage(iy,im,ir) = nnz(ok)/expectedDays;

                % Preserve the original complete-month rule:
                % no interpolation, no coverage rescaling.
                if all(ok)
                    monthlyQ(iy,im,ir) = sum(q)*86400/1e9;
                end
            end
        end
    end

    Q = nan(NY,4);

    for iy = 1:NY
        for s = 1:4
            q = reshape(monthlyQ(iy,5:8,GROUPS{s}),4,[]);
            cov = reshape(monthlyCoverage(iy,5:8,GROUPS{s}),4,[]);

            if all(isfinite(q(:))) && all(q(:)>=0) && ...
               all(isfinite(cov(:))) && all(cov(:)>=1-1e-6)
                Q(iy,s) = sum(q(:));
            end
        end
    end

    fprintf('May-August ArcticGRO Q totals calculated.\n');

    %% 4. READ ORIGINAL ESA CCI SEPTEMBER SSS
    G = readSeptemberOriginal(ESA_DIR,YEARS,MOUTH_LON,MOUTH_LAT, ...
        RADIUS_KM,ESA_VERSION);

    A = double(G.sss);          % pixel x year
    % Subtract each pixel's climatology once. Differences between years
    % are invariant to this shift, and only anomalies are archived.
    A = A - mean(A,2,'omitnan');
    G = rmfield(G,'sss');
else
    data = load(inputFile);
    assert(isequal(data.YEARS,YEARS) && data.RADIUS_KM==RADIUS_KM && ...
        isequal(data.SYSTEMS,SYSTEMS),'Rebuild after changing the study domain.');
    Q = data.Q;
    A = data.A;
    G = data.G;
end

NP = size(A,1);

assert(NP>0 && size(A,2)==NY, ...
    'Unexpected ESA CCI September SSS array dimensions.');

REF = false(NP,4);
ANOM = nan(NY,4);
VALID_PIXELS = zeros(NY,4);
REFERENCE_PIXELS = zeros(1,4);
SSS_COVERAGE = nan(NY,4);

for s = 1:4
    REF(:,s) = G.roi(:,s) & ...
        sum(isfinite(A),2)>=ceil(STABLE_FRACTION*NY);

    nRef = nnz(REF(:,s));
    REFERENCE_PIXELS(s) = nRef;

    for iy = 1:NY
        ok = REF(:,s) & isfinite(A(:,iy));
        nValid = nnz(ok);

        VALID_PIXELS(iy,s) = nValid;
        SSS_COVERAGE(iy,s) = nValid/max(nRef,1);

        if nRef>0 && nValid>=MIN_SSS_PIXELS && ...
           SSS_COVERAGE(iy,s)>=MIN_SSS_COVERAGE
            ANOM(iy,s) = mean(A(ok,iy),'omitnan');
        end
    end
end

fprintf('ESA CCI September fields read for %d years.\n',NY);
for s = 1:4
    fprintf('%-24s reference pixels = %d\n', ...
        SYSTEMS{s},REFERENCE_PIXELS(s));
end

%% 5. BUILD THE ORIGINAL 5% MAY-AUGUST Q-MATCHED PAIR SET
% The pair eligibility follows the original Figure 3 source:
%   (1) both annual Q totals valid;
%   (2) both annual SSS anomalies pass the annual coverage rule;
%   (3) relative Q difference <=5%;
%   (4) calendar-year gap <=10 years;
%   (5) >=12 identical valid September SSS pixels for the pair.

pairRows = {};

for s = 1:4
    for iy = 1:NY-1
        for jy = iy+1:NY

            yearA = YEARS(iy);
            yearB = YEARS(jy);

            if yearB-yearA>MAX_YEAR_GAP
                continue;
            end

            if ~all(isfinite([Q(iy,s),Q(jy,s),ANOM(iy,s),ANOM(jy,s)]))
                continue;
            end

            relQ = abs(Q(jy,s)-Q(iy,s))/mean([Q(iy,s),Q(jy,s)]);

            if relQ>MATCH_REL_Q
                continue;
            end

            common = REF(:,s) & isfinite(A(:,iy)) & isfinite(A(:,jy));

            if nnz(common)<MIN_SSS_PIXELS
                continue;
            end

            % Regional mean difference is calculated over identical pixels.
            signedDifference = mean(A(common,jy)-A(common,iy),'omitnan');
            absoluteDifference = abs(signedDifference);

            pairRows(end+1,:) = {s,SYSTEMS{s},yearA,yearB, ...
                Q(iy,s),Q(jy,s),relQ,nnz(common), ...
                signedDifference,absoluteDifference}; %#ok<SAGROW>
        end
    end
end

assert(~isempty(pairRows), ...
    'No matched pairs passed the original Q and September SSS criteria.');

PAIR = cell2table(pairRows,'VariableNames', ...
    {'SystemIndex','System','YearA','YearB', ...
     'RiverInputA_km3','RiverInputB_km3','RelQDiff', ...
     'CommonSSSPixels','SSSDiff_PSU','AbsSSSDiff_PSU'});

PAIR.System = string(PAIR.System);

fprintf('\nSSS-eligible matched-pair counts:\n');
actualCounts = zeros(1,4);
for s = 1:4
    actualCounts(s) = nnz(PAIR.SystemIndex==s);
    fprintf('  %-24s n = %d\n',SYSTEMS{s},actualCounts(s));
end

% Reference counts from the original manuscript/source are a QC check only.
REFERENCE_COUNTS = [13 9 18 21];
if ~isequal(actualCounts,REFERENCE_COUNTS)
    warning(['Matched-pair counts differ from the original Figure 3 reference ' ...
        '[13 9 18 21]. Check the local source files before ' ...
        'accepting the figure; the script will not force these counts.']);
end

%% 6. BUILD FOUR PIXELWISE MAPS FROM THE SAME MATCHED PAIRS
% For each pixel:
%   median over all valid matched pairs of abs(SSS_yearB - SSS_yearA).
% At least MIN_PAIRS_PER_PIXEL pairwise contrasts are required to display
% a pixel. The actual number of contrasts per pixel is retained for map rendering.

MAP_MEDIAN = nan(NP,4);
MAP_NPAIRS = zeros(NP,4,'uint16');

for s = 1:4
    pairIndex = find(PAIR.SystemIndex==s);
    nPair = numel(pairIndex);

    assert(nPair>0,'No eligible matched pairs for %s.',SYSTEMS{s});

    pixelPairDiff = nan(NP,nPair,'single');

    for k = 1:nPair
        row = PAIR(pairIndex(k),:);

        iA = find(YEARS==row.YearA,1);
        iB = find(YEARS==row.YearB,1);

        common = REF(:,s) & isfinite(A(:,iA)) & isfinite(A(:,iB));
        pixelPairDiff(common,k) = single(abs(A(common,iB)-A(common,iA)));
    end

    nAvailable = sum(isfinite(pixelPairDiff),2);
    medPixel = median(pixelPairDiff,2,'omitnan');

    MAP_NPAIRS(:,s) = uint16(nAvailable);

    % Do not show pixels supported by fewer than three matched contrasts.
    medPixel(nAvailable<MIN_PAIRS_PER_PIXEL) = NaN;
    MAP_MEDIAN(:,s) = double(medPixel);

    fprintf('%s: %d matched pairs; %d pixels shown (>= %d pair contrasts).\n', ...
        SHORT{s},nPair,nnz(isfinite(MAP_MEDIAN(:,s))),MIN_PAIRS_PER_PIXEL);
end

%% 7. COMMON COLOUR SCALE FOR ALL FOUR MAPS
allMapValues = MAP_MEDIAN(isfinite(MAP_MEDIAN));
assert(~isempty(allMapValues), ...
    'No pixels passed the minimum matched-pair map coverage criterion.');

% One common upper limit across all four systems.
MAP_CMAX = max(1,ceil(max(allMapValues)*2)/2);
MAP_CMAP = sequentialBlueOrange(256);

writetable(PAIR,fullfile(cfg.outputRoot,'Figure3_pairs.csv'));
% Table A1 includes the pairs that pass September SSS coverage tests.
% The discharge-only cohort for Figure 4 is exported separately.
A1 = PAIR(:,{'System','YearA','YearB','RiverInputA_km3','RiverInputB_km3'});
A1.DeltaQ_percent = 100*PAIR.RelQDiff;
writetable(A1,fullfile(cfg.outputRoot,'TableA1.csv'));
lon = G.lon; lat = G.lat;
save(fullfile(cfg.outputRoot,'Figure3_maps.mat'),'lon','lat','MAP_MEDIAN', ...
    'MAP_NPAIRS','SYSTEMS','REFERENCE_PIXELS','VALID_PIXELS','SSS_COVERAGE');

if cfg.rebuild
    %% 8. CREATE THE PUBLICATION FIGURE (MAPS ABOVE, SUMMARY PANEL BELOW)
    fig = figure('Color','w','Renderer','painters', ...
        'Units','centimeters','Position',[1.5 1.5 18.5 18.2]);

    % Four map panels placed first (more compact), then the summary panel below.
    mapPos = { ...
        [.055 .615 .405 .255], ...
        [.500 .615 .405 .255], ...
        [.055 .325 .405 .255], ...
        [.500 .325 .405 .255]};

    axMap = gobjects(1,4);
    for s = 1:4
        axMap(s) = axes('Parent',fig,'Position',mapPos{s});
    end

    % Bottom summary panel.
    axA = axes('Parent',fig,'Position',[.19 .075 .73 .20]);
    axA.Tag = 'summary';
    G.x = nan(NP,4);
    G.y = nan(NP,4);

    %% TOP BLOCK: FOUR SYSTEM-WIDE SPATIAL MAPS
    for s = 1:4
        nSystemPairs = nnz(PAIR.SystemIndex==s);
        drawSystemMap(axMap(s),fig,s,G,MAP_MEDIAN(:,s), ...
            MAP_NPAIRS(:,s),nSystemPairs,MAP_CMAX,MAP_CMAP, ...
            MAP_CENTRE_LON(s),MAP_CENTRE_LAT(s), ...
            MOUTH_LON,MOUTH_LAT,BASIN_ROOT, ...
            SYSTEMS,SEA_LABELS,MIN_PAIRS_PER_PIXEL, ...
            OCEAN,LAND,COAST,MOUTH_COLOR);
        % Save projected coordinates for the entire footprint. This lets
        % the archived map show any recomputed subset of eligible pixels.
        roi = G.roi(:,s);
        [G.x(roi,s),G.y(roi,s)] = m_ll2xy(G.lon(roi),G.lat(roi));
    end

    % One shared colour scale across all four spatial panels.
    for s = 1:4
        colormap(axMap(s),MAP_CMAP);
        caxis(axMap(s),[0 MAP_CMAX]);
    end

    % Shared colour bar for the map block.
    posLast = axMap(4).Position;
    cb = colorbar(axMap(4),'eastoutside');
    axMap(4).Position = posLast;
    cb.Units = 'normalized';
    cb.Position = [.922 .33 .014 .54];
    cb.FontName = 'Arial';
    cb.FontSize = 7.6;
    cb.TickDirection = 'out';
    cb.Box = 'off';
    cb.Label.String = '|\Delta SSS| (PSU)';
    cb.Label.FontName = 'Arial';
    cb.Label.FontSize = 8.0;
    save(inputFile,'Q','A','G','YEARS','RADIUS_KM','SYSTEMS');
else
    % Keep the projected coastline but replace all data layers and
    % recompute the pair distribution in the lower panel.
    fig = archivedMap('Figure3');
    for s = 1:4
        h = findobj(fig,'Tag',sprintf('contrast%d',s));
        use = G.roi(:,s) & isfinite(MAP_MEDIAN(:,s));
        set(h,'XData',G.x(use,s),'YData',G.y(use,s),'CData',MAP_MEDIAN(use,s));
        caxis(h.Parent,[0 MAP_CMAX]);
    end
    axA = findobj(fig,'Tag','summary');
    cla(axA);
end

%% BOTTOM BLOCK: ALL MATCHED-PAIR SEPTEMBER SSS DIFFERENCES
hold(axA,'on');
box(axA,'off');
grid(axA,'on');

markers = {'o','s','^','d'};
xMax = max(1,max(PAIR.AbsSSSDiff_PSU)*1.12);
for basin = 1:numel(SHORT)
    values = PAIR.AbsSSSDiff_PSU(PAIR.SystemIndex==basin);
    n = numel(values);
    if n==0
        continue;
    end

    % Each point is one matched pair. The thick line spans the middle 50%.
    pointRows = basin + 0.12 + 0.09*sin((1:n)'*2.47);
    scatter(axA,values,pointRows,23,markers{basin}, ...
        'MarkerFaceColor',COL(basin,:),'MarkerEdgeColor','w', ...
        'LineWidth',0.45,'MarkerFaceAlpha',0.82);

    q25 = percentileLinear(values,25);
    q75 = percentileLinear(values,75);
    summaryRow = basin-0.14;
    plot(axA,[q25 q75],[summaryRow summaryRow],'-', ...
        'Color',INK,'LineWidth',2.0);
    plot(axA,median(values,'omitnan'),summaryRow,'d', ...
        'MarkerSize',4.3,'MarkerFaceColor',INK,'MarkerEdgeColor','w');

    text(axA,xMax,basin,sprintf('n = %d',n), ...
        'HorizontalAlignment','right','FontName','Arial', ...
        'FontSize',7.7,'Color',MUTED);
end

set(axA,'XLim',[0 xMax],'YLim',[0.55 4.45],'YDir','reverse', ...
    'YTick',1:4,'YTickLabel',SHORT,'XGrid','on','YGrid','off', ...
    'FontName','Arial','FontSize',8.2,'LineWidth',0.8,'TickDir','out');
xlabel(axA,'|\Delta SSS| (PSU)', ...
    'FontName','Arial','FontSize',8.3);

if cfg.rebuild
    %% Panel labels
    annotation(fig,'textbox',[.03 .88 .04 .03],'String','(a)', ...
        'EdgeColor','none','FontName','Arial','FontSize',10.5,'FontWeight','bold');
    annotation(fig,'textbox',[.03 .28 .04 .03],'String','(b)', ...
        'EdgeColor','none','FontName','Arial','FontSize',10.5,'FontWeight','bold');
end

%% Export
exportPaperPng(fig, mfilename);
end

%% Local functions
function G = readSeptemberOriginal(folder,years,mlon,mlat,radius,versionTag)
    samplePattern = sprintf('*-%04d0915-%s.nc',years(1),versionTag);
    sample = dir(fullfile(folder,sprintf('%04d',years(1)),samplePattern));

    assert(numel(sample)==1, ...
        'ESA CCI sample file missing or ambiguous: %s',samplePattern);

    sampleFile = fullfile(sample(1).folder,sample(1).name);
    lon = double(ncread(sampleFile,'lon'));
    lat = double(ncread(sampleFile,'lat'));

    assert(isequal(size(lon),size(lat)), ...
        'ESA CCI longitude and latitude dimensions differ.');

    [nx,ny] = size(lon);

    ROI = false(nx,ny,4);

    for s = 1:3
        ROI(:,:,s) = geoRadius(lon,lat,mlon(s),mlat(s),radius);
    end

    % Kara is the union of the Yenisei and Ob river-mouth sectors.
    ROI(:,:,4) = geoRadius(lon,lat,mlon(4),mlat(4),radius) | ...
                 geoRadius(lon,lat,mlon(5),mlat(5),radius);

    ids = find(any(ROI,3) & isfinite(lon) & isfinite(lat));

    G.lon = lon(ids);
    G.lat = lat(ids);
    G.roi = false(numel(ids),4);

    for s = 1:4
        m = ROI(:,:,s);
        G.roi(:,s) = m(ids);
    end

    G.sss = nan(numel(ids),numel(years),'single');

    for iy = 1:numel(years)
        yr = years(iy);
        pattern = sprintf('*-%04d0915-%s.nc',yr,versionTag);
        files = dir(fullfile(folder,sprintf('%04d',yr),pattern));

        if numel(files)~=1
            warning('ESA CCI September %d file missing or ambiguous.',yr);
            continue;
        end

        fn = fullfile(files(1).folder,files(1).name);

        timeValue = double(ncread(fn,'time'));
        fileDate = datetime(1970,1,1)+days(timeValue(1));

        assert(year(fileDate)==yr && month(fileDate)==9, ...
            'ESA CCI time coordinate mismatch in %s.',fn);

        z = reshape(double(ncread(fn,'sss')),nx,ny);
        qSSS = reshape(ncread(fn,'sss_qc'),nx,ny);
        qISC = reshape(ncread(fn,'isc_qc'),nx,ny);
        qLSC = reshape(ncread(fn,'lsc_qc'),nx,ny);

        % Exact QC rule from the original Figure 3 source.
        valid = isfinite(z) & z>=0 & z<=45 & ...
            qSSS==0 & qISC==0 & qLSC==0;

        values = z(ids);
        values(~valid(ids)) = NaN;

        G.sss(:,iy) = single(values);

        fprintf('ESA CCI September %d: %d valid pixels in four-system ROI.\n', ...
            yr,nnz(isfinite(values)));
    end
end

function drawSystemMap(ax,fig,s,G,mapValues,nPairValues,nSystemPairs, ...
    cmax,cmap,centreLon,centreLat,mouthLon,mouthLat,basinRoot, ...
    systems,seaLabels,minPairs,oceanColor,landColor,coastColor,mouthColor)

    axes(ax); %#ok<LAXES>
    hold(ax,'on');

    m_proj('stereographic','lat',centreLat,'long',centreLon,'radius',20);
    set(ax,'Color',oceanColor);

    % Base map.
    m_coast('patch',landColor,'edgecolor',coastColor,'linewidth',.45);

    % Determine map extent from the full 450-km analysis footprint, not
    % only the pixels that pass the pair-count display threshold.
    roi = G.roi(:,s);
    [xROI,yROI] = m_ll2xy(G.lon(roi),G.lat(roi));

    if s==4
        mouthIDs = [4 5];
    else
        mouthIDs = s;
        if s>=2, mouthIDs = s+0; end
        % System 1 -> mouth 1; system 2 -> mouth 2; system 3 -> mouth 3.
    end

    [xMouth,yMouth] = m_ll2xy(mouthLon(mouthIDs),mouthLat(mouthIDs));

    extentOK = isfinite(xROI)&isfinite(yROI);
    xExtent = [xROI(extentOK);xMouth(:)];
    yExtent = [yROI(extentOK);yMouth(:)];

    assert(~isempty(xExtent) && ~isempty(yExtent), ...
        'Could not establish map extent for %s.',systems{s});

    xRange = max(xExtent)-min(xExtent);
    yRange = max(yExtent)-min(yExtent);
    cx = (max(xExtent)+min(xExtent))/2;
    cy = (max(yExtent)+min(yExtent))/2;

    % Match projected map extent to the physical axes aspect ratio.
    pos = ax.Position;
    figPos = fig.Position;
    panelRatio = (pos(3)*figPos(3))/(pos(4)*figPos(4));

    dx = max(xRange*1.12,1e-3);
    dy = max(yRange*1.12,1e-3);

    if dx/dy<panelRatio
        dx = dy*panelRatio;
    else
        dy = dx/panelRatio;
    end

    xlim(ax,cx+[-.5 .5]*dx);
    ylim(ax,cy+[-.5 .5]*dy);

    % Pairwise median absolute SSS difference.
    use = roi & isfinite(mapValues) & ...
        double(nPairValues)>=minPairs;

    [xData,yData] = m_ll2xy(G.lon(use),G.lat(use));
    zData = mapValues(use);

    assert(nnz(use)>0, ...
        'No pixels pass the >=%d-pair map threshold for %s.', ...
        minPairs,systems{s});

    scatter(ax,xData,yData,13,zData,'s','filled', ...
        'MarkerEdgeColor','none','Tag',sprintf('contrast%d',s));

    colormap(ax,cmap);
    caxis(ax,[0 cmax]);

    % Optional basin boundaries from the same source used in the previous
    % Figure 3 map workflow.
    plotBasinOutline(ax,basinRoot,s);

    % Coastline on top of the data.
    m_coast('line','color',coastColor,'linewidth',.50);

    % River-mouth markers. Kara includes both Yenisei and Ob.
    for k = mouthIDs
        m_plot(mouthLon(k),mouthLat(k),'^', ...
            'MarkerSize',5.0, ...
            'MarkerFaceColor',mouthColor, ...
            'MarkerEdgeColor','w','LineWidth',.45);
    end

    title(ax,sprintf('%s', systems{s},nSystemPairs), ...
        'FontName','Arial','FontSize',8.7,'FontWeight','bold');

    % Small sea label, placed in the upper part of each map.
    text(ax,.50,.90,seaLabels{s},'Units','normalized', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName','Arial','FontSize',7.6,'FontAngle','italic', ...
        'Color',[.19 .32 .43]);

    set(ax,'XTick',[],'YTick',[],'Box','on', ...
        'XColor',[.75 .80 .83],'YColor',[.75 .80 .83], ...
        'LineWidth',.65,'Layer','top');
end

function plotBasinOutline(ax,basinRoot,systemIndex)
    if systemIndex==1
        keys = {'maken'};
    elseif systemIndex==2
        keys = {'kolyma'};
    elseif systemIndex==3
        keys = {'lena'};
    else
        keys = {'yenisei','ob'};
    end

    for k = 1:numel(keys)
        key = keys{k};
        file = fullfile(basinRoot,key,[key '.mat']);

        if ~isfile(file)
            continue;
        end

        try
            S = load(file,key);
            if isfield(S,key)
                xy = S.(key);
                if isnumeric(xy) && size(xy,1)==2
                    m_plot(xy(1,:),xy(2,:), ...
                        'Color',[.68 .52 .42],'LineWidth',.65);
                end
            end
        catch ME
            warning('Could not draw %s basin outline: %s',key,ME.message);
        end
    end
end

function ok = geoRadius(lon,lat,lon0,lat0,radiusKm)
    dl = mod(lon-lon0+180,360)-180;
    a = sind((lat-lat0)/2).^2 + ...
        cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    ok = 2*6371*asin(sqrt(max(0,min(1,a))))<=radiusKm;
end

function cmap = sequentialBlueOrange(n)
    anchors = [ ...
        247 249 249; ...
        205 224 231; ...
        133 180 196; ...
         62 126 157; ...
        200 112  77]/255;
    cmap = interp1(linspace(0,1,size(anchors,1)),anchors, ...
        linspace(0,1,n)','linear');
end

function q = percentileLinear(x,p)
    x = sort(double(x(isfinite(x))));
    if isempty(x)
        q = NaN;
        return;
    end
    if numel(x)==1
        q = x(1);
        return;
    end
    z = 1+(numel(x)-1)*p/100;
    lo = floor(z);
    hi = ceil(z);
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
