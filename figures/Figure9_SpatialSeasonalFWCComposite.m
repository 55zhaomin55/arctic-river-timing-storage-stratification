function Figure9_SpatialSeasonalFWCComposite()
% Figure 9: Seasonal maps of freshwater content.

%% 1. COMPUTE COMPOSITES
D = loadShelfData();
SPATIAL = D.SPATIAL;

cfg = openresearch_config();
BASIN_ROOT = cfg.basinRoot;
RIVER_SHP = cfg.riverShapefile;
SEA_SHP = cfg.seaShapefile;

%% 3. FIXED SETTINGS
SYSTEMS = D.SYSTEMS;
SEA_LABELS = {'Beaufort Sea','East Siberian Sea','Laptev Sea','Kara Sea'};
MONTHS = {'June','July','August','September'};
PANEL_LETTERS = {'(a)','(b)','(c)','(d)'};

% Mouths: Mackenzie, Kolyma, Lena, Yenisei, Ob
MOUTH_LON = [-136.5 160 130 80 70];
MOUTH_LAT = [69.5 70 72 73 73];

% Same system centres as the Figure 3 framework.
MAP_CENTRE_LON = [-136.5 160 130 75];
MAP_CENTRE_LAT = [71.0 72.0 74.0 74.0];

% Compact, restrained palette.
OCEAN = [236 245 250]/255;
LAND  = [247 246 243]/255;
COAST = [124 139 148]/255;
SEA_BORDER = [190 181 164]/255;
BASIN_EDGE = [0.68 0.52 0.42];
MOUTH_COLOR = [0.78 0.30 0.23];
SEA_TEXT = [0.19 0.32 0.43];

% Basin fills matching the established study-area style.
BASIN_FILL = [ ...
    186 205 225; ... Mackenzie
    215 194 221; ... Kolyma
    203 229 190; ... Lena
    231 223 155; ... Yenisei
    230 196 176] / 255;

% Basin keys.
BASIN_KEYS = {'maken','kolyma','lena','yenisei','ob'};

% Shelf system -> basin polygons:
% 1 Mackenzie, 2 Kolyma, 3 Lena, 4 Kara = Yenisei + Ob
BASIN_INDEX_BY_SYSTEM = {1,2,3,[4 5]};

% Kara uses both Yenisei and Ob river mouths.
MOUTH_INDEX_BY_SYSTEM = {1,2,3,[4 5]};

%% 5. SHARED COLOUR SCALE
allVals = [];
for s = 1:4
    allVals = [allVals; double(SPATIAL(s).MeanFWC_mm(:))]; %#ok<AGROW>
end
allVals = allVals(isfinite(allVals));
cmax = percentileAbs_local(allVals,98);
if ~isfinite(cmax) || cmax<=0
    cmax = max(abs(allVals));
end
if ~isfinite(cmax) || cmax<=0
    cmax = 1;
end
cmax = ceil(cmax/50)*50;
CMAP = divergingBlueOrange_local(256);

if ~cfg.rebuild
    fig = archivedMap('Figure9');
    % Repaint all 16 projected fields from the newly computed composites.
    for s = 1:4
        for m = 1:4
            layer = findobj(fig,'Tag',sprintf('FWC_%d_%d',s,m));
            v = SPATIAL(s).MeanFWC_mm(:,m);
            assert(isscalar(layer) && numel(layer.XData)==numel(v), ...
                'The map grid changed. Rebuild from the original products.');
            layer.CData = v(:);
        end
    end
    set(findall(fig,'Type','axes'),'CLim',[-cmax cmax]);
    exportPaperPng(fig,mfilename);
    return
end

assert(exist('m_proj','file')==2 && exist('m_coast','file')==2, ...
    'M_Map is required.');
assert(exist('shaperead','file')==2, ...
    'Mapping Toolbox shaperead is required.');
assert(isfile(RIVER_SHP), 'River shapefile not found: %s', RIVER_SHP);
assert(isfile(SEA_SHP),   'Sea-boundary shapefile not found: %s', SEA_SHP);

%% 4. LOAD BASIN OUTLINES, RIVER LINES, SEA BOUNDARIES
BASINS = cell(1,5);
for k = 1:5
    key = BASIN_KEYS{k};
    file = fullfile(BASIN_ROOT,key,[key '.mat']);
    assert(isfile(file), 'Missing basin MAT file: %s', file);
    S = load(file,key);
    assert(isfield(S,key), 'Variable %s not found in %s.', key, file);
    xy = double(S.(key));
    assert(isnumeric(xy) && size(xy,1)==2, ...
        'Invalid basin coordinates in %s; expected 2xN.', file);
    xy(1,:) = wrap180_local(xy(1,:));
    BASINS{k} = xy;
end

RIVER_NETWORK = loadVisibleBasinRivers(RIVER_SHP,BASINS,BASIN_INDEX_BY_SYSTEM);

SEAS = shaperead(SEA_SHP);

%% 6. FIGURE AND COMPACT EQUAL-SIZE PANEL LAYOUT
fig = figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[1.2 1.2 22.0 20.5]);

% Tight 4x4 grid + shared colorbar at right.
left = 0.065;
right = 0.115;
bottom = 0.08;
top = 0.08;
hgap = 0.022;
vgap = 0.030;

axW = (1-left-right-3*hgap)/4;
axH = (1-bottom-top-3*vgap)/4;

xPos = left + (0:3)*(axW+hgap);
yTop = 1-top-axH;
yPos = yTop - (0:3)*(axH+vgap);

ax = gobjects(4,4);
for irow = 1:4
    for icol = 1:4
        ax(irow,icol) = axes('Parent',fig, ...
            'Position',[xPos(icol) yPos(irow) axW axH]);
    end
end

%% 7. DRAW ALL 16 MAPS
for s = 1:4
    for m = 1:4
        drawSeasonalMapMonth(ax(s,m),fig,s,m,SPATIAL(s), ...
            BASINS,BASIN_INDEX_BY_SYSTEM{s}, ...
            RIVER_NETWORK{s},SEAS, ...
            MOUTH_LON,MOUTH_LAT,MOUTH_INDEX_BY_SYSTEM{s}, ...
            MAP_CENTRE_LON(s),MAP_CENTRE_LAT(s), ...
            SYSTEMS{s},SEA_LABELS{s},MONTHS{m},PANEL_LETTERS{m}, ...
            cmax,CMAP, ...
            OCEAN,LAND,COAST,SEA_BORDER, ...
            BASIN_EDGE,BASIN_FILL,SEA_TEXT,MOUTH_COLOR);
    end
end

%% 8. SHARED COLORBAR
cbAx = axes('Parent',fig,'Position',[0.905 0.08 0.001 0.84], ...
    'Visible','off');
colormap(cbAx,CMAP);
caxis(cbAx,[-cmax cmax]);

cb = colorbar(cbAx);
cb.Position = [0.912 0.08 0.012 0.84];
cb.FontName = 'Arial';
cb.FontSize = 7.6;
cb.TickDirection = 'out';
cb.Box = 'off';
ylabel(cb,'May-referenced 0-10 m FWC difference (mm)', ...
    'FontName','Arial','FontSize',8.0);

%% Export
exportPaperPng(fig, mfilename);
end

%% Local functions
function drawSeasonalMapMonth(ax,fig,s,m,SP, ...
    BASINS,theseBasins,riverSegments,SEAS, ...
    mouthLon,mouthLat,mouthIDs, ...
    centreLon,centreLat,systemName,seaLabel,monthLabel,panelLetter, ...
    cmax,cmap, ...
    oceanColor,landColor,coastColor,seaBorderColor, ...
    basinEdgeColor,basinFillColors,seaTextColor,mouthColor)

    axes(ax); %#ok<LAXES>
    hold(ax,'on');

    % Same map logic as Figure 3: stereographic + extent fitted to panel.
    m_proj('stereographic','lat',centreLat,'long',centreLon,'radius',20);
    set(ax,'Color',oceanColor);

    % Base coastline/land.
    m_coast('patch',landColor,'edgecolor',coastColor,'linewidth',0.40);

    % Determine extent from the full spatial ROI + mouth points.
    lonAll = double(SP.Lon(:));
    latAll = double(SP.Lat(:));
    useROI = isfinite(lonAll) & isfinite(latAll);

    [xROI,yROI] = m_ll2xy(lonAll(useROI),latAll(useROI));
    [xMouth,yMouth] = m_ll2xy(mouthLon(mouthIDs),mouthLat(mouthIDs));

    xExtent = [xROI(:); xMouth(:)];
    yExtent = [yROI(:); yMouth(:)];
    xExtent = xExtent(isfinite(xExtent));
    yExtent = yExtent(isfinite(yExtent));

    xRange = max(xExtent)-min(xExtent);
    yRange = max(yExtent)-min(yExtent);
    cx = (max(xExtent)+min(xExtent))/2;
    cy = (max(yExtent)+min(yExtent))/2;

    pos = ax.Position;
    figPos = fig.Position;
    panelRatio = (pos(3)*figPos(3))/(pos(4)*figPos(4));

    dx = max(xRange*1.10,1e-3);
    dy = max(yRange*1.10,1e-3);

    if dx/dy < panelRatio
        dx = dy*panelRatio;
    else
        dy = dx/panelRatio;
    end

    xlim(ax,cx+[-0.5 0.5]*dx);
    ylim(ax,cy+[-0.5 0.5]*dy);

    % Data for this month.
    val = double(SP.MeanFWC_mm(:,m));
    use = isfinite(val) & isfinite(lonAll) & isfinite(latAll);
    [xData,yData] = m_ll2xy(lonAll(use),latAll(use));

    scatter(ax,xData,yData,12,val(use),'s','filled', ...
        'MarkerEdgeColor','none','Tag',sprintf('FWC_%d_%d',s,m));

    colormap(ax,cmap);
    caxis(ax,[-cmax cmax]);

    % Basin polygons.
    for ib = theseBasins
        xy = BASINS{ib};
        m_patch(xy(1,:),xy(2,:),basinFillColors(ib,:), ...
            'edgecolor',basinEdgeColor,'linewidth',0.65, ...
            'facealpha',0.20);
        m_line(xy(1,:),xy(2,:), ...
            'color',basinEdgeColor,'linewidth',0.60);
    end

    % Sea boundaries.
    for js = 1:numel(SEAS)
        if isfield(SEAS(js),'X') && ~isempty(SEAS(js).X)
            sx = wrap180_local(double(SEAS(js).X));
            sy = double(SEAS(js).Y);
            m_line(sx,sy,'color',seaBorderColor,'linewidth',0.42);
        end
    end

    % Coastline again on top.
    m_coast('line','color',coastColor,'linewidth',0.42);
    drawBasinRivers(riverSegments);

    % Mouth markers.
    for k = mouthIDs
        m_plot(mouthLon(k),mouthLat(k),'^', ...
            'MarkerSize',4.8, ...
            'MarkerFaceColor',mouthColor, ...
            'MarkerEdgeColor','w', ...
            'LineWidth',0.40);
    end

    % Titles only for top row, with panel letters across months.
    if s == 1
        title(ax,sprintf('%s %s',panelLetter,monthLabel), ...
            'FontName','Arial','FontSize',8.8,'FontWeight','bold');
    end

    % Row labels outside axes, once per row.
    if m == 1
        text(ax,-0.06,0.50,systemName,'Units','normalized', ...
            'Rotation',90,'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'FontName','Arial','FontSize',7.6,'FontWeight','bold', ...
            'Color',[0.18 0.20 0.22]);
    end

    % Small sea label.
    text(ax,0.50,0.91,seaLabel,'Units','normalized', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName','Arial','FontSize',6.6,'FontAngle','italic', ...
        'Color',seaTextColor);

    if m==1
        basinLabels = {'Mackenzie Basin','Kolyma Basin','Lena Basin', ...
            'Yenisei Basin','Ob Basin'};
        labelX = [0.045 0.045 0.045 0.58 0.045];
        for basin = theseBasins
            text(ax,labelX(basin),0.065,basinLabels{basin},'Units','normalized', ...
                'FontName','Arial','FontSize',6.2,'FontWeight','bold', ...
                'Color',[0.30 0.22 0.16],'VerticalAlignment','bottom', ...
                'BackgroundColor',[0.975 0.970 0.957],'Margin',0.75,'Clipping','on');
        end
    end

    set(ax,'XTick',[],'YTick',[],'Box','on', ...
        'XColor',[0.76 0.80 0.82], 'YColor',[0.76 0.80 0.82], ...
        'LineWidth',0.60,'Layer','top');


end

function lon = wrap180_local(lon)
    lon = mod(lon+180,360)-180;
end

function cmap = divergingBlueOrange_local(n)
    anchors = [ ...
         47 105 148; ...
        152 186 207; ...
        245 243 239; ...
        223 171 141; ...
        202 105  67]/255;
    cmap = interp1(linspace(0,1,size(anchors,1)), anchors, ...
        linspace(0,1,n)', 'linear');
end

function q = percentileAbs_local(x,p)
    x = abs(double(x(isfinite(x))));
    x = sort(x);
    if isempty(x)
        q = NaN; return;
    end
    if numel(x)==1
        q = x(1); return;
    end
    z = 1 + (numel(x)-1)*p/100;
    lo = floor(z);
    hi = ceil(z);
    if lo==hi
        q = x(lo);
    else
        q = x(lo) + (z-lo)*(x(hi)-x(lo));
    end
end
