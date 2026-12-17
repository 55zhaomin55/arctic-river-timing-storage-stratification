function fig=plotBudgetTransport(cfg,D,C,outputName)
% Recalculate the transport field, unit vectors and shelf budgets.
SYSTEMS=D.SYSTEMS;
[T,keys,M,C]=budgetContrasts(D,C,0);
writetable(T,fullfile(cfg.outputRoot,'Figure10_budget.csv'));

pool=[];
for k=1:numel(M), tmp=M{k}; pool=[pool;abs(tmp(isfinite(tmp)))]; end %#ok<AGROW>
cmax=max(100,ceil(percentile(pool,98)/100)*100);
fprintf('Colour scale saturates at +/- %g mm (%.2f%% of cells).\n',cmax,100*mean(pool>cmax));
CMAP=divergingBlueOrange(257);

if cfg.rebuild
    BASIN_ROOT=cfg.basinRoot;
    RIVER_SHP=cfg.riverShapefile;
    SEA_SHP=cfg.seaShapefile;
    assert(exist('m_proj','file')==2 && exist('m_coast','file')==2, ...
        'M_Map is required. Add the M_Map toolbox to the MATLAB path.');
    assert(exist('shaperead','file')==2, ...
        'Mapping Toolbox shaperead is required.');
    assert(isfile(RIVER_SHP),'River shapefile not found: %s',RIVER_SHP);
    assert(isfile(SEA_SHP),'Sea-boundary shapefile not found: %s',SEA_SHP);


    SEA_LABELS = {'Beaufort Sea','East Siberian Sea','Laptev Sea','Kara Sea'};
    MONTHS_PLOT = {'July convergence','August convergence'};
    PANEL_LETTERS = {'(a)','(b)','(c)','(d)'};

    % Same river-mouth coordinates and map centres as Figure 9.
    MOUTH_LON = [-136.5 160 130 80 70];
    MOUTH_LAT = [69.5 70 72 73 73];

    MAP_CENTRE_LON = [-136.5 160 130 75];
    MAP_CENTRE_LAT = [71.0 72.0 74.0 74.0];

    BASIN_KEYS = {'maken','kolyma','lena','yenisei','ob'};
    BASIN_INDEX_BY_SYSTEM = {1,2,3,[4 5]};
    MOUTH_INDEX_BY_SYSTEM = {1,2,3,[4 5]};


    % Figures 1 and 9 geographic palette.
    OCEAN = [236 245 250]/255;
    LAND = [247 246 243]/255;
    COAST = [124 139 148]/255;
    SEA_BORDER = [190 181 164]/255;
    BASIN_EDGE = [0.68 0.52 0.42];
    MOUTH_COLOR = [0.82 0.24 0.17];
    SEA_TEXT = [0.19 0.32 0.43];
    BASIN_TEXT = [0.30 0.22 0.16];

    BASIN_FILL = [ ...
        186 205 225; ...
        215 194 221; ...
        203 229 190; ...
        231 223 155; ...
        230 196 176]/255;

    %% 3. LOAD BASIN POLYGONS, RIVER LINES AND SEA BOUNDARIES
    BASINS = cell(1,5);
    for k = 1:5
        key = BASIN_KEYS{k};
        file = fullfile(BASIN_ROOT,key,[key '.mat']);
        assert(isfile(file),'Missing basin MAT file: %s',file);

        S = load(file,key);
        assert(isfield(S,key),'Variable %s not found in %s.',key,file);

        xy = double(S.(key));
        assert(isnumeric(xy)&&size(xy,1)==2, ...
            'Invalid basin coordinates in %s; expected 2 x N.',file);

        xy(1,:) = wrap180(xy(1,:));
        BASINS{k} = xy;
    end

    RIVER_NETWORK = loadVisibleBasinRivers(RIVER_SHP,BASINS,BASIN_INDEX_BY_SYSTEM);

    SEAS = shaperead(SEA_SHP);

    fig=figure('Color','w','Units','centimeters','Position',[1 1 23 21],'Renderer','painters');
else
    % Only geography, projection and labels are reused. Refresh the fields,
    % arrow directions, colour limits and the entire third column below.
    fig=archivedMap('Figure10');
    delete(findall(fig,'Tag','budgetSeries'));
    cb=findall(fig,'Type','ColorBar');
    assert(isscalar(cb),'Expected one transport colour scale.');
    cb.Limits=[-cmax cmax]; cb.Ticks=linspace(-cmax,cmax,5);
end
for is=1:4
    y=.761-(is-1)*.218;
    for jm=1:2
        tag=sprintf('Transport%d_%d',is,jm);
        if cfg.rebuild
            ax=axes('Parent',fig,'Position',[.054+(jm-1)*.273 y .258 .193]);
            drawRedistributionMap(ax,fig,is,jm,M{is,jm},C,...
              BASINS,BASIN_INDEX_BY_SYSTEM{is},RIVER_NETWORK{is},SEAS,...
              MOUTH_LON,MOUTH_LAT,MOUTH_INDEX_BY_SYSTEM{is},...
              MAP_CENTRE_LON(is),MAP_CENTRE_LAT(is),SYSTEMS{is},SEA_LABELS{is},...
              MONTHS_PLOT{jm},PANEL_LETTERS{jm},cmax,CMAP,OCEAN,LAND,COAST,SEA_BORDER,...
              BASIN_EDGE,BASIN_FILL,BASIN_TEXT,SEA_TEXT,MOUTH_COLOR);
            ax.Tag=tag;
        else
            ax=findall(fig,'Type','axes','Tag',tag);
            assert(isscalar(ax),'Missing map axes %s.',tag);
            use=C.TRANSPORT_MASK{is} & isfinite(M{is,jm}) & ...
                isfinite(C.LON_LOCAL{is}) & isfinite(C.LAT_LOCAL{is});
            cloud=findall(ax,'Tag','convergence');
            assert(isscalar(cloud) && isequal(use,ax.UserData.mask), ...
                'The transport domain has changed. Rebuild the geographic layers.');
            cloud.CData=M{is,jm}(use);
            caxis(ax,[-cmax cmax]);
            arrows(ax,ax.UserData.X,ax.UserData.Y,C,is,jm,use);
        end
    end
    budgetCombo(fig,[.664 y .319 .193],T,SYSTEMS{is},keys,is,...
        {'Discharge','Net export','FWV'},[.05 .32 .29]);
    if is==1, title(gca,'(c) Freshwater input, export and storage','FontSize',9,'FontWeight','bold'); end
end
if cfg.rebuild
    budgetScale(fig,CMAP,cmax,[.086 .034 .461 .011],'Cumulative freshwater convergence difference (mm)');
end
exportPaperPng(fig,outputName);
end

function arrows(ax,X,Y,C,s,m,mask)
% Rotate grid-aligned TOPAZ components to the plotted stereographic axes.
[ex,nx]=gradient(X); [ey,ny]=gradient(Y);
u=C.dX{s,m}*C.sx; v=C.dY{s,m}*C.sy;
a=u.*nx./hypot(nx,ny)+v.*ex./hypot(ex,ey);
b=u.*ny./hypot(nx,ny)+v.*ey./hypot(ex,ey);
mag=hypot(a,b); [i,j]=ndgrid(1:size(X,1),1:size(X,2));
step=max(3,ceil(max(size(X))/12));
ok=mask & mod(i-1,step)==0 & mod(j-1,step)==0 & mag>0 & isfinite(mag);
len=.042*diff(xlim(ax));
h=findall(ax,'Tag','transportVectors');
if isempty(h)
    quiver(ax,X(ok),Y(ok),len*a(ok)./mag(ok),len*b(ok)./mag(ok),0,...
        'Color',[.12 .19 .23],'MaxHeadSize',1,'LineWidth',.55,'Clipping','on','Tag','transportVectors');
else
    set(h,'XData',X(ok),'YData',Y(ok),'UData',len*a(ok)./mag(ok),'VData',len*b(ok)./mag(ok));
end
end

function drawRedistributionMap(ax,fig,s,m,val,C, ...
    BASINS,theseBasins,riverSegments,SEAS, ...
    mouthLon,mouthLat,mouthIDs, ...
    centreLon,centreLat,systemName,seaLabel,monthLabel,panelLetter, ...
    cmax,cmap,oceanColor,landColor,coastColor,seaBorderColor, ...
    basinEdgeColor,basinFillColors,basinTextColor,seaTextColor,mouthColor)

    axes(ax); %#ok<LAXES>
    hold(ax,'on');

    % Same stereographic projection and extent-fitting algorithm as Figure 9.
    m_proj('stereographic','lat',centreLat,'long',centreLon,'radius',20);
    set(ax,'Color',oceanColor);

    % Land and coastline.
    m_coast('patch',landColor,'edgecolor',coastColor,'linewidth',0.40);

    lonAll = double(C.LON_LOCAL{s});
    latAll = double(C.LAT_LOCAL{s});
    useROI = isfinite(lonAll)&isfinite(latAll);

    [xROI,yROI] = m_ll2xy(lonAll(useROI),latAll(useROI));
    [xMouth,yMouth] = m_ll2xy(mouthLon(mouthIDs),mouthLat(mouthIDs));

    xExtent = [xROI(:);xMouth(:)];
    yExtent = [yROI(:);yMouth(:)];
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
    if dx/dy<panelRatio
        dx=dy*panelRatio;
    else
        dy=dx/panelRatio;
    end

    xlim(ax,cx+[-0.5 0.5]*dx);
    ylim(ax,cy+[-0.5 0.5]*dy);

    % Cumulative mean convergence contrast.
    mask = C.TRANSPORT_MASK{s};
    use = mask & isfinite(val) & isfinite(lonAll) & isfinite(latAll);
    [xData,yData] = m_ll2xy(lonAll(use),latAll(use));

    scatter(ax,xData,yData,13.5,val(use),'s','filled', ...
        'MarkerEdgeColor','none','Tag','convergence');

    colormap(ax,cmap);
    caxis(ax,[-cmax cmax]);

    [X,Y]=m_ll2xy(lonAll,latAll);
    ax.UserData=struct('X',X,'Y',Y,'mask',use);
    arrows(ax,X,Y,C,s,m,use);
    % Catchment polygons: same MAT polygons and fill style as Figure 9.
    for ib = theseBasins
        xy = BASINS{ib};
        m_patch(xy(1,:),xy(2,:),basinFillColors(ib,:), ...
            'edgecolor',basinEdgeColor,'linewidth',0.62, ...
            'facealpha',0.18);
        m_line(xy(1,:),xy(2,:), ...
            'color',basinEdgeColor,'linewidth',0.58);
    end

    % Sea boundaries.
    for js = 1:numel(SEAS)
        if isfield(SEAS(js),'X') && ~isempty(SEAS(js).X)
            sx = wrap180(double(SEAS(js).X));
            sy = double(SEAS(js).Y);
            m_line(sx,sy,'color',seaBorderColor,'linewidth',0.40);
        end
    end

    % Coastline on top of the ocean fields and geographic overlays.
    m_coast('line','color',coastColor,'linewidth',0.42);

    drawBasinRivers(riverSegments);

    % River-mouth markers.
    for k = mouthIDs
        m_plot(mouthLon(k),mouthLat(k),'^', ...
            'MarkerSize',5.2,'MarkerFaceColor',mouthColor, ...
            'MarkerEdgeColor','w','LineWidth',0.45);
    end

    % Month titles and panel letters across the top row.
    if s==1
        title(ax,sprintf('%s %s',panelLetter,monthLabel), ...
            'FontName','Arial','FontSize',8.8,'FontWeight','bold');
    end

    % Basin-system labels, once per row.
    if m==1
        text(ax,-0.06,0.50,systemName,'Units','normalized', ...
            'Rotation',90,'HorizontalAlignment','center', ...
            'VerticalAlignment','middle','Clipping','off', ...
            'FontName','Arial','FontSize',7.6,'FontWeight','bold', ...
            'Color',[0.18 0.20 0.22]);
    end

    % Sea name.
    text(ax,0.50,0.91,seaLabel,'Units','normalized', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontName','Arial','FontSize',6.6,'FontAngle','italic', ...
        'Color',seaTextColor);

    % Match Figure 9's catchment labels in the first column.
    if m==1
        basinLabels = {'Mackenzie Basin','Kolyma Basin','Lena Basin', ...
            'Yenisei Basin','Ob Basin'};
        labelX = [0.045 0.045 0.045 0.58 0.045];
        for basin = theseBasins
            text(ax,labelX(basin),0.065,basinLabels{basin},'Units','normalized', ...
                'FontName','Arial','FontSize',6.2,'FontWeight','bold', ...
                'Color',basinTextColor,'VerticalAlignment','bottom', ...
                'BackgroundColor',[0.975 0.970 0.957],'Margin',0.75,'Clipping','on');
        end
    end

    set(ax,'XTick',[],'YTick',[],'Box','on', ...
        'XColor',[0.76 0.80 0.82],'YColor',[0.76 0.80 0.82], ...
        'LineWidth',0.60,'Layer','top');
end

function lon = wrap180(lon)
    lon = mod(lon+180,360)-180;
end

function q = percentile(x,p)
    x = sort(double(x(isfinite(x))));
    if isempty(x), q=NaN; return; end
    if numel(x)==1, q=x(1); return; end
    z = 1+(numel(x)-1)*p/100;
    lo = floor(z);
    hi = ceil(z);
    if lo==hi
        q=x(lo);
    else
        q=x(lo)+(z-lo)*(x(hi)-x(lo));
    end
end

function cmap = divergingBlueOrange(n)
    anchors = [ ...
         47 105 148; ...
        152 186 207; ...
        245 243 239; ...
        223 171 141; ...
        202 105  67]/255;
    cmap = interp1(linspace(0,1,size(anchors,1)),anchors, ...
        linspace(0,1,n)','linear');
end
