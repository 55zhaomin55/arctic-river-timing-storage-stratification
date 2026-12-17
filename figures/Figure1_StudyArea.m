function Figure1_StudyArea()
% Figure 1: Study area.

cfg = openresearch_config();
if ~cfg.rebuild
    fig = archivedMap('Figure1');
    exportPaperPng(fig,mfilename);
    return
end

basinRoot = cfg.basinRoot;
seaShp = cfg.seaShapefile;
riverShp = cfg.riverShapefile;

assert(exist('m_proj','file') == 2, 'M_Map is not installed or is not on the MATLAB path.');
assert(isfile(seaShp), 'Missing IHO sea-boundary shapefile: %s', seaShp);

%% Basin data
keys  = {'maken','kolyma','lena','yenisei','ob'};
names = {'Mackenzie','Kolyma','Lena','Yenisei','Ob'};

% Restore distinct colours for the five contributing basins.
basinColors = [ ...
    186 205 225; ... % Mackenzie
    215 194 221; ... % Kolyma
    203 229 190; ... % Lena
    231 223 155; ... % Yenisei
    230 196 176] / 255; % Ob

B = cell(1,numel(keys));
for k = 1:numel(keys)
    f = fullfile(basinRoot, keys{k}, [keys{k} '.mat']);
    assert(isfile(f), 'Missing basin MAT file: %s', f);
    v = load(f, keys{k});
    B{k} = v.(keys{k});
    assert(isnumeric(B{k}) && size(B{k},1) == 2, ...
        'Invalid basin coordinate array in %s; expected a 2-by-N numeric array.', f);
end

%% Map colours
C.ocean     = [236 245 250] / 255;
C.land      = [246 245 241] / 255;
C.coast     = [126 139 148] / 255;
C.isobath   = [72 132 174] / 255;   % 200-m isobath
C.seaBorder = [105 90 130] / 255;  % IHO boundaries
C.river     = [139 174 197] / 255;  % river network
C.edge      = [61 70 79] / 255;
C.seaText   = [15 35 55] / 255;
C.station   = [193 64 56] / 255;

%% Figure and main axes
fig = figure('Color','w', 'Units','centimeters', ...
    'Position',[2 2 20.0 19.0], 'Renderer','painters');
ax = axes(fig, 'Position',[0.025 0.025 0.95 0.95]);
axes(ax);
hold(ax,'on');

m_proj('stereographic','lat',90,'long',0,'radius',50);
m_grid('box','on','xtick',[],'ytick',[], ...
    'backgroundcolor',C.ocean, ...
    'color',[0.78 0.82 0.85], 'linewidth',0.45);

%% 200-m isobath
try
    m_etopo2('contour',[-200 -200], ...
        'color',C.isobath, 'linewidth',0.95);
catch ME
    warning('200-m isobath could not be drawn: %s', ME.message);
end

%% IHO marginal-sea boundaries
S = shaperead(seaShp);
for j = 1:numel(S)
    if isfield(S,'X') && ~isempty(S(j).X)
        m_line(S(j).X,S(j).Y, ...
            'color',C.seaBorder, 'linestyle','--', 'linewidth',0.95);
    end
end

%% Coastline and catchments
m_coast('patch',C.land, ...
    'edgecolor',C.coast, 'linewidth',0.50);

for k = 1:numel(keys)
    xy = B{k};
    m_patch(xy(1,:),xy(2,:),basinColors(k,:), ...
        'edgecolor',C.edge, 'linewidth',0.80);
end

%% Major river network, clipped to retained catchments
if isfile(riverShp)
    try
        RR = shaperead(riverShp);
        ids = [1462 1463 1450 669 758 661 662 663 722];
        ids = ids(ids <= numel(RR));

        for j = ids
            x = RR(j).X;
            y = RR(j).Y;
            keep = false(size(x));

            for k = 1:numel(B)
                poly = B{k};
                keep = keep | inpolygon(x,y,poly(1,:),poly(2,:));
            end

            x(~keep) = NaN;
            y(~keep) = NaN;

            if any(isfinite(x))
                m_line(x,y,'color',C.river,'linewidth',0.55);
            end
        end
    catch ME
        warning('River layer skipped: %s', ME.message);
    end
end

%% Basin labels
labelLon = [-123.0 151.5 121.5 90.0 78.0];
labelLat = [62.5 70.0 67.4 63.8 59.7];

for k = 1:numel(keys)
    m_text(labelLon(k),labelLat(k),names{k}, ...
        'fontname','Arial', 'fontsize',10.0, ...
        'fontweight','bold', 'color',[0.11 0.13 0.15], ...
        'horizontalalignment','center', ...
        'verticalalignment','middle', 'interpreter','none');
end

%% Marginal-sea labels
seaNames = {'Beaufort Sea','East Siberian Sea', ...
            'Laptev Sea','Kara Sea'};
seaLon = [-140 164 126 77];
seaLat = [76.8 77.5 79.0 79.0];

for k = 1:numel(seaNames)
    m_text(seaLon(k),seaLat(k),seaNames{k}, ...
        'fontname','Arial', 'fontsize',9.5, ...
        'fontweight','bold', 'fontangle','italic', ...
        'color',C.seaText, ...
        'horizontalalignment','center', ...
        'verticalalignment','middle', 'interpreter','none');
end

m_text(0,90,'Arctic Ocean', ...
    'fontname','Arial', 'fontsize',12.5, ...
    'fontangle','italic', 'color',[0.33 0.47 0.57], ...
    'horizontalalignment','center', ...
    'verticalalignment','middle', 'interpreter','none');

%% Discharge gauging stations (drawn last)
stationLon = [-133.74 158.72 127.39 86.48 66.60];
stationLat = [67.45 68.73 70.68 67.43 66.63];

m_plot(stationLon,stationLat,'^', ...
    'linestyle','none', ...
    'markersize',7.0, ...
    'markerfacecolor',C.station, ...
    'markeredgecolor','w', 'linewidth',0.85);

%% Compact legend inside the polar circle (lower-left)
axLeg = axes(fig,'Position',[0.055 0.04 0.20 0.11], ...
    'Color','none', 'Visible','off');
hold(axLeg,'on');
axis(axLeg,[0 1 0 1]);
axis(axLeg,'off');

h1 = plot(axLeg,[0.02 0.22],[0.80 0.80],'-','color',C.river,'linewidth',1.0);
h2 = plot(axLeg,[0.02 0.22],[0.58 0.58],'-','color',C.isobath,'linewidth',1.2);
h3 = plot(axLeg,[0.02 0.22],[0.36 0.36],'--','color',C.seaBorder,'linewidth',0.95);
h4 = plot(axLeg,0.12,0.14,'^','linestyle','none', ...
    'markersize',6.0,'markerfacecolor',C.station, ...
    'markeredgecolor','w','linewidth',0.7);

text(axLeg,0.27,0.80,'River network', ...
    'FontName','Arial','FontSize',8.0,'VerticalAlignment','middle');
text(axLeg,0.27,0.58,'200-m isobath', ...
    'FontName','Arial','FontSize',8.0,'VerticalAlignment','middle');
text(axLeg,0.27,0.36,'IHO sea boundaries', ...
    'FontName','Arial','FontSize',8.0,'VerticalAlignment','middle');
text(axLeg,0.27,0.14,'Discharge gauging station', ...
    'FontName','Arial','FontSize',8.0,'VerticalAlignment','middle');

%% Export
exportPaperPng(fig, mfilename);
end
