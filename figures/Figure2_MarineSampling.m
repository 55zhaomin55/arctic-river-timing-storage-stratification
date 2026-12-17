function Figure2_MarineSampling()
% Figure 2: Marine sampling domains.

cfg = openresearch_config();
inputFile = fullfile(cfg.processedRoot,'Figure2.mat');
%% Sampling-domain definitions
R_OUT = 450;       % geodesic radius (km)
BMIN = 5;           % minimum shelf depth (m)
BMAX = 200;         % maximum shelf depth (m)

SYS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
       'Lena-Laptev','Ob-Yenisei-Kara'};
MOUTH_LON = {-136.5,160,130,[80 70]};
MOUTH_LAT = {69.5,70,72,[73 73]};
SEA_LABELS = {'Beaufort Sea','East Siberian Sea','Laptev Sea','Kara Sea'};
SEA_LON = [-145 164 121 63];
SEA_LAT = [74.5 75.6 77.0 76.2];
RIVER_NAMES = {'Mackenzie','Kolyma','Lena','Yenisei','Ob'};
RIVER_LON = [-127 151 119 91 67];
RIVER_LAT = [67.0 67.1 68.4 68.8 67.4];

%% Colour palette
% Selected to remain distinguishable under common colour-vision deficiencies.
C.ocean      = [236 245 250]/255;
C.land       = [246 245 241]/255;
C.coast      = [126 139 148]/255;
C.iho        = [190 181 164]/255;  % subdued warm grey
C.grid       = [207 218 225]/255;
C.text       = [41 59 72]/255;
C.muted      = [94 111 122]/255;
C.radius     = [213 94 0]/255;     % vermilion: 450 km radius
C.domain     = [245 220 166]/255; % pale amber: panel (b) Kolyma shelf fill
C.domainEdge = [166 100 0]/255;   % darker amber outline
C.mouth      = [38 52 62]/255;

% Four-system colours used ONLY for the filled shelf masks in panel (a).
% The original panel layout, projection, labels, circles and panel (b)
% remain unchanged.
C.system = [ ...
     72 132 174;   % Mackenzie-Beaufort
    207 135  83;   % Kolyma-East Siberian
     91 157 132;   % Lena-Laptev
    155 132 180] / 255;
C.systemEdge = C.system .* 0.72;

if cfg.rebuild
    TOPAZ = cfg.topazDir;
    SEA_SHP = cfg.seaShapefile;
    RIVER_SHP = cfg.riverShapefile;

    assert(exist('m_proj','file')==2 && exist('m_coast','file')==2, ...
        'Please install M_Map and add it to the MATLAB path.');
    assert(isfile(SEA_SHP), 'Missing IHO sea-boundary shapefile: %s', SEA_SHP);
    assert(isfile(RIVER_SHP), 'Missing Natural Earth river shapefile: %s', RIVER_SHP);

    %% Read TOPAZ4B grid and construct the marine shelf masks
    f = locateTOPAZ(TOPAZ,2010,4);
    lon  = double(ncread(f,'longitude'));
    lat  = double(ncread(f,'latitude'));
    bath = double(ncread(f,'model_depth'));
    assert(isequal(size(lon),size(lat),size(bath)), ...
        'TOPAZ4 longitude, latitude and model_depth do not align.');

    marine = isfinite(lon) & isfinite(lat) & isfinite(bath) & ...
             bath >= BMIN & bath <= BMAX;
    MASK = cell(4,1);
    for s = 1:4
        d = inf(size(lon));
        for j = 1:numel(MOUTH_LON{s})
            d = min(d,greatCircleKm(lon,lat,MOUTH_LON{s}(j),MOUTH_LAT{s}(j)));
        end
        MASK{s} = marine & d < R_OUT;
        assert(nnz(MASK{s}) > 20,'No marine sampling cells for %s',SYS{s});
        fprintf('%-25s: %d shelf cells within 450 km\n',SYS{s},nnz(MASK{s}));
    end

    %% Report shelf-domain areas
    x = double(ncread(f,'x'));
    y = double(ncread(f,'y'));
    dx = abs(median(diff(x)))*100;
    dy = abs(median(diff(y)))*100;
    A = dx*dy*((1+sind(lat))/2).^2; % km2; retain original TOPAZ area expression
    % Retain only the areas (km^2) of the qualifying shelf cells.
    shelfArea = cellfun(@(mask) A(mask),MASK,'UniformOutput',false);
    save(inputFile,'shelfArea','SYS','R_OUT','BMIN','BMAX');
else
    D = load(inputFile);
    assert(isequal(D.SYS,SYS) && D.R_OUT==R_OUT && D.BMIN==BMIN && D.BMAX==BMAX, ...
        'Rebuild the samples after changing domain settings.');
    shelfArea = D.shelfArea;
end

Ncells = cellfun(@numel,shelfArea);
Area_km2 = cellfun(@sum,shelfArea);
domains = table(string(SYS(:)),Ncells,Area_km2, ...
    'VariableNames',{'System','Ncells','Area_km2'});
writetable(domains,fullfile(cfg.outputRoot,'Figure2_domains.csv'));
if ~cfg.rebuild
    fig = archivedMap('Figure2');
    exportPaperPng(fig,mfilename);
    return
end

% A single categorical field is used for panel (a), avoiding repeated
% colormap changes and preserving four distinct system colours.
% If two independent masks overlap, the nearest river mouth determines
% the display colour only; the original MASK{s} arrays remain unchanged.
domainID = zeros(size(lon),'uint8');
nearestDistance = inf(size(lon));
for s = 1:4
    d = inf(size(lon));
    for j = 1:numel(MOUTH_LON{s})
        d = min(d,greatCircleKm(lon,lat,MOUTH_LON{s}(j),MOUTH_LAT{s}(j)));
    end
    use = MASK{s} & d < nearestDistance;
    domainID(use) = uint8(s);
    nearestDistance(use) = d(use);
end

% Plot just the domain footprints plus a two-cell collar. Keeping every
% cell on the hemisphere would enlarge the editable map with blank layers.
[ii,jj] = find(domainID>0);
rows = max(1,min(ii)-2):min(size(lon,1),max(ii)+2);
cols = max(1,min(jj)-2):min(size(lon,2),max(jj)+2);
domainID = domainID(rows,cols);
lon = lon(rows,cols);
lat = lat(rows,cols);
MASK{2} = MASK{2}(rows,cols);

%% Figure canvas
% 17.5 cm wide landscape layout; labels are sized for this final physical width.
fig = figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[2 2 17.0 9.5]);

%% Panel (a): Arctic-wide 450 km mouth-centred circles
ax1 = axes('Parent',fig,'Position',[0.010 0.045 0.510 0.910]);
axes(ax1); hold(ax1,'on');
m_proj('stereographic','lat',90,'long',0,'radius',22.8);
m_grid('box','off','xtick',[],'ytick',[], ...
    'backgroundcolor',C.ocean,'color',C.grid,'linewidth',0.40);

for lt = [70 80]
    phi = linspace(-180,180,721);
    m_line(phi,lt+zeros(size(phi)),'color',C.grid,'linewidth',0.45);
end

% NEW: fill the four 5-200 m / 450-km shelf domains on the original
% Arctic-wide polar map. Everything else in the original layout is retained.
domainPlot = nan(size(domainID));
domainPlot(domainID > 0) = double(domainID(domainID > 0));
hDomain = m_pcolor(lon,lat,domainPlot);
shading(ax1,'flat');
set(hDomain,'EdgeColor','none','FaceColor','flat', ...
    'FaceAlpha','flat','AlphaData',double(domainID > 0), ...
    'AlphaDataMapping','none');
colormap(ax1,C.system);
caxis(ax1,[0.5 4.5]);

% Fine outlines help distinguish the four filled shelf domains.
for isys = 1:4
    try
        m_contour(lon,lat,double(domainID==isys),[0.5 0.5], ...
            'LineColor',C.systemEdge(isys,:),'LineWidth',0.65);
    catch
    end
end

m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',0.45);
plotIHO(SEA_SHP,C.iho,0.45);

% Draw the five main channels visible inside the polar map.
rivers = shaperead(RIVER_SHP);
riverNames = lower(strtrim(erase(string({rivers.name}),char(0))));
mainNames = ["mackenzie","kolyma","lena","yenisey","ob"];
isChannel = startsWith(strtrim(string({rivers.featurecla})),"River",'IgnoreCase',true);
for river = rivers(ismember(riverNames,mainNames) & isChannel).'
    m_line(river.X,river.Y,'Color',[0.17 0.39 0.54],'LineWidth',0.80);
end

% Each dashed circle represents the same 450 km geodesic radius.
% A single line is drawn per circle; the former duplicate red overplot is removed.
for s = 1:4
    for j = 1:numel(MOUTH_LON{s})
        [ll,pp] = geodesicRing(MOUTH_LON{s}(j),MOUTH_LAT{s}(j),R_OUT);
        m_line(ll,pp,'LineStyle','--','Color',C.radius,'LineWidth',1.05);
    end
end

% Geographic labels
for s = 1:4
    m_text(SEA_LON(s),SEA_LAT(s),SEA_LABELS{s}, ...
        'FontName','Arial','FontSize',7.8,'FontWeight','bold', ...
        'FontAngle','italic','Color',C.text, ...
        'HorizontalAlignment','center','Interpreter','none');
end
for j = 1:5
    m_text(RIVER_LON(j),RIVER_LAT(j),RIVER_NAMES{j}, ...
        'FontName','Arial','FontSize',7.7,'FontWeight','bold', ...
        'Color',C.muted,'HorizontalAlignment','center','Interpreter','none');
end
m_text(0,90,'Arctic Ocean','FontName','Arial','FontSize',9.2, ...
    'FontAngle','italic','Color',[0.32 0.48 0.59], ...
    'HorizontalAlignment','center','Interpreter','none');

%% Panel (b): Kolyma example showing the 5–200 m marine shelf mask
ax2 = axes('Parent',fig,'Position',[0.565 0.085 0.420 0.815]);
axes(ax2); hold(ax2,'on');
m_proj('mercator','lon',[142 178],'lat',[65.5 77.5]);
m_grid('box','on','xtick',[145 155 165 175], ...
    'ytick',[66 70 74],'fontsize',6.8,'fontname','Arial', ...
    'backgroundcolor',C.ocean,'color',C.grid,'linewidth',0.40);

s = 2;
% Draw the 5–200 m mask as contiguous coloured grid cells rather than
% thousands of stippled points. NaNs outside the mask leave the ocean visible.
maskPlot = nan(size(MASK{s}));
maskPlot(MASK{s}) = 1;
hMask = m_pcolor(lon,lat,maskPlot);
shading(ax2,'flat');
set(hMask,'EdgeColor','none','FaceColor','flat');
colormap(ax2,[C.ocean; C.domain]);
caxis(ax2,[0 1]);

% Draw coastlines and IHO boundaries above the shelf fill.
m_coast('patch',C.land,'edgecolor',C.coast,'linewidth',0.50);
plotIHO(SEA_SHP,C.iho,0.45);

% Outer boundary of the actual marine shelf mask
m_contour(lon,lat,double(MASK{s}),[0.5 0.5], ...
    'LineColor',C.domainEdge,'LineWidth',0.95);

% 450 km distance circle and river-mouth marker
[ll,pp] = geodesicRing(MOUTH_LON{s},MOUTH_LAT{s},R_OUT);
m_line(ll,pp,'LineStyle','--','Color',C.radius,'LineWidth',1.15);
m_plot(MOUTH_LON{s},MOUTH_LAT{s},'o','MarkerSize',4.2, ...
    'MarkerFaceColor',C.mouth,'MarkerEdgeColor','w','LineWidth',0.65);

% Direct annotations identify the domain, radius, and river mouth.
m_text(160.0,68.35,'Kolyma mouth','FontName','Arial','FontSize',7.1, ...
    'FontWeight','bold','Color',C.text,'HorizontalAlignment','left', ...
    'Interpreter','none');
m_text(166.6,74.15,'450 km','FontName','Arial','FontSize',7.5, ...
    'FontWeight','bold','Color',C.radius,'HorizontalAlignment','center', ...
    'BackgroundColor',C.ocean,'Margin',0.5,'Interpreter','none');
m_text(161.7,72.7,'Shelf domain (5–200 m)','FontName','Arial', ...
    'FontSize',7.2,'FontWeight','bold','Color',C.text, ...
    'HorizontalAlignment','center','BackgroundColor',C.domain, ...
    'Margin',0.5,'Interpreter','none');

% Small in-panel key for the IHO boundary line; other features are directly labelled.
m_line([144.5 147.5],[66.55 66.55],'Color',C.iho,'LineWidth',0.9);
m_text(148.2,66.55,'IHO sea boundary','FontName','Arial','FontSize',6.4, ...
    'Color',C.muted,'HorizontalAlignment','left','Interpreter','none');

%% Panel labels: lowercase letters in parentheses
annotation(fig,'textbox',[0.035 0.925 0.08 0.055], ...
    'String','(a)','LineStyle','none','FontName','Arial', ...
    'FontSize',9.5,'FontWeight','bold','Color',C.text, ...
    'Margin',0);
annotation(fig,'textbox',[0.580 0.925 0.08 0.055], ...
    'String','(b)','LineStyle','none','FontName','Arial', ...
    'FontSize',9.5,'FontWeight','bold','Color',C.text, ...
    'Margin',0);

%% Export
exportPaperPng(fig, mfilename);
end

%% Local functions
function fn = locateTOPAZ(folder,yr,mo)
    ff = dir(fullfile(folder,sprintf('%04d',yr), ...
        sprintf('*_%04d%02d15_*.nc',yr,mo)));
    assert(numel(ff)==1,'Expected one TOPAZ file: %04d-%02d',yr,mo);
    fn = fullfile(ff(1).folder,ff(1).name);
end

function d = greatCircleKm(lon,lat,lon0,lat0)
    dl = mod(lon-lon0+180,360)-180;
    h = sind((lat-lat0)/2).^2 + ...
        cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d = 2*6371*asin(sqrt(max(0,min(1,h))));
end

function [ll,pp] = geodesicRing(lon0,lat0,rKm)
    theta = linspace(0,2*pi,361);
    delta = rKm/6371;
    p0 = deg2rad(lat0);
    l0 = deg2rad(lon0);
    p = asin(sin(p0)*cos(delta)+cos(p0)*sin(delta).*cos(theta));
    l = l0+atan2(sin(theta).*sin(delta).*cos(p0), ...
        cos(delta)-sin(p0).*sin(p));
    ll = mod(rad2deg(l)+180,360)-180;
    pp = rad2deg(p);
    for j = numel(ll)-1:-1:1
        if abs(ll(j+1)-ll(j)) > 180
            ll = [ll(1:j) NaN ll(j+1:end)];
            pp = [pp(1:j) NaN pp(j+1:end)];
        end
    end
end

function plotIHO(file,edge,width)
    if ~isfile(file) || exist('shaperead','file')~=2
        return;
    end
    try
        ss = shaperead(file);
        for j = 1:numel(ss)
            if isfield(ss,'X') && ~isempty(ss(j).X)
                m_line(ss(j).X,ss(j).Y,'Color',edge,'LineWidth',width);
            end
        end
    catch ME
        warning('IHO marginal-sea boundaries unavailable: %s',ME.message);
    end
end
