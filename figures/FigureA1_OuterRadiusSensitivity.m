function FigureA1_OuterRadiusSensitivity()
% Figure A1. Recalculate shelf areas and September SSS sensitivity.
cfg = openresearch_config();
inputFile = fullfile(cfg.processedRoot,'FigureA1.mat');
YEARS  = (2010:2023)';
MONTHS = 4:9;                 % April–September
NY     = numel(YEARS);
NM     = numel(MONTHS);

RADII       = [350 450 550 600];
BASE_RADIUS = 450;
NR          = numel(RADII);

BATH_MIN = 5;
BATH_MAX = 200;
ZCAP     = 50;
SREF     = 34.8;

SYS = {'Mackenzie-Beaufort','Kolyma-East Siberian', ...
       'Lena-Laptev','Ob-Yenisei-Kara'};
SHORT = {'Mackenzie–Beaufort','Kolyma–East Siberian', ...
         'Lena–Laptev','Ob–Yenisei–Kara'};
NS = numel(SYS);

% River-mouth coordinates
MLON = {-136.5,160,130,[80 70]};
MLAT = {  69.5, 70, 72,[73 73]};

% Colorblind-friendly palette
COLORS = [0 114 178;
          213  94   0;
            0 158 115;
          204 121 167] / 255;

if cfg.rebuild
    TOPAZ = cfg.topazDir;
    ESA = cfg.esaDir;
    assert(isfolder(TOPAZ),'TOPAZ folder not found: %s',TOPAZ);
    assert(isfolder(ESA),  'ESA CCI folder not found: %s',ESA);

    %% 2. Read TOPAZ grid
    f0 = findOriginalTOPAZ(TOPAZ,YEARS(1),MONTHS(1));

    lonAll  = double(ncread(f0,'longitude'));
    latAll  = double(ncread(f0,'latitude'));
    bathAll = double(ncread(f0,'model_depth'));
    xAll    = double(ncread(f0,'x'));
    yAll    = double(ncread(f0,'y'));
    Zall    = double(ncread(f0,'depth'));
    Zall    = Zall(:);

    assert(isequal(size(lonAll),size(latAll),size(bathAll)), ...
        'TOPAZ lon/lat/bath dimension mismatch.');
    assert(isequal(size(lonAll),[numel(xAll) numel(yAll)]), ...
        'Unexpected TOPAZ grid dimensions.');

    nz = find(Zall>=ZCAP,1,'first');
    assert(~isempty(nz) && nz>=2, 'Unable to identify ZCAP level in TOPAZ depth.');
    Z = Zall(1:nz);

    % Approximate cell area on the polar stereographic grid.
    % TOPAZ4B x/y coordinates are expressed in units of 100 km.
    % The native grid spacing is 0.125 coordinate units = 12.5 km.
    % Convert coordinate spacing to metres before calculating cell area.
    XY_UNIT_TO_M = 100000;  % 1 TOPAZ x/y coordinate unit = 100 km

    dx = abs(median(diff(xAll))) * XY_UNIT_TO_M;  % m
    dy = abs(median(diff(yAll))) * XY_UNIT_TO_M;  % m

    % Polar-stereographic grid-cell area correction.
    Aall = dx * dy .* ((1 + sind(latAll))/2).^2;  % m^2

    % Check that the converted grid spacing is consistent with TOPAZ4B's
    % nominal horizontal resolution (approximately 12.5 km).
    assert(dx > 1e4 && dx < 1.5e4 && dy > 1e4 && dy < 1.5e4, ...
        'Unexpected TOPAZ grid spacing after coordinate conversion: dx=%.1f m, dy=%.1f m.',dx,dy);
    fprintf('TOPAZ grid spacing: dx = %.2f km, dy = %.2f km\n',dx/1000,dy/1000);

    %% 3. Compute stable TOPAZ shelf area under different outer radii
    cellDistance = cell(NS,1);
    cellArea = cell(NS,1);
    for s = 1:NS
        fprintf('\nTOPAZ system %d/%d: %s\n',s,NS,SYS{s});

        dist = inf(size(lonAll));
        for m = 1:numel(MLON{s})
            dist = min(dist, gcKm(lonAll,latAll,MLON{s}(m),MLAT{s}(m)));
        end

        eligible = isfinite(lonAll) & isfinite(latAll) & isfinite(bathAll) & ...
                   bathAll>=BATH_MIN & bathAll<=BATH_MAX & ...
                   dist<=max(RADII);

        [ii,jj] = find(eligible);
        assert(~isempty(ii),'No eligible marine cells found for %s.',SYS{s});

        ix = min(ii):max(ii);
        iy = min(jj):max(jj);

        wet      = eligible(ix,iy);
        depthCap = min(bathAll(ix,iy), ZCAP);
        ids      = find(wet);

        distVals = dist(ix,iy);
        distVals = distVals(ids);

        areaVals = Aall(ix,iy);
        areaVals = areaVals(ids);

        nWet = numel(ids);
        F = nan(nWet, NY*NM, 'single');

        for ky = 1:NY
            for km = 1:NM
                it = (ky-1)*NM + km;
                fn = findOriginalTOPAZ(TOPAZ,YEARS(ky),MONTHS(km));
                S3 = readSalinity(fn,ix,iy,nz);
                fw = integrateFWC(S3,Z,depthCap,wet,SREF);
                F(:,it) = single(fw(ids));
            end
            fprintf('  Read %04d (%d/%d)\n',YEARS(ky),ky,NY);
        end

        stable = all(isfinite(F),2);
        assert(nnz(stable)>=30,'Too few stable TOPAZ cells for %s.',SYS{s});

        cellDistance{s} = distVals(stable);
        cellArea{s} = areaVals(stable);
    end

    %% 4. Read ESA CCI September SSS under different outer radii
    fprintf('\nReading ESA CCI September SSS, 2010–2023 ...\n');

    ss0 = findSeptemberESA(ESA,YEARS(1));
    lonESA = double(ncread(ss0,'lon'));
    latESA = double(ncread(ss0,'lat'));
    assert(isequal(size(lonESA),size(latESA)),'ESA lon/lat dimension mismatch.');

    [nxESA,nyESA] = size(lonESA);

    % Distances from each pixel to each system
    dESA = inf(numel(lonESA),NS);
    for s = 1:NS
        d = inf(size(lonESA));
        for m = 1:numel(MLON{s})
            d = min(d, gcKm(lonESA,latESA,MLON{s}(m),MLAT{s}(m)));
        end
        dESA(:,s) = d(:);
    end

    idxESA = find(any(dESA<=max(RADII),2) & isfinite(lonESA(:)) & isfinite(latESA(:)));
    assert(~isempty(idxESA),'No ESA pixels found near the shelf systems.');

    % Read all Septembers once
    Sraw = nan(numel(idxESA),NY,'single');
    for ky = 1:NY
        fn = findSeptemberESA(ESA,YEARS(ky));
        z    = double(ncread(fn,'sss',   [1 1 1],[nxESA nyESA 1]));
        q_sss= double(ncread(fn,'sss_qc',[1 1 1],[nxESA nyESA 1]));
        q_ice= double(ncread(fn,'isc_qc',[1 1 1],[nxESA nyESA 1]));
        q_lnd= double(ncread(fn,'lsc_qc',[1 1 1],[nxESA nyESA 1]));

        good = isfinite(z) & z>=0 & z<=45 & q_sss==0 & q_ice==0 & q_lnd==0;

        pix = z(idxESA);
        pix(~good(idxESA)) = NaN;
        Sraw(:,ky) = single(pix);

        fprintf('  ESA CCI %04d complete\n',YEARS(ky));
    end

    ESA_SSS  = nan(NY,NR,NS);   % annual regional mean September SSS
    ESA_NPIX = zeros(NS,NR);    % number of stable reference pixels

    STABLE_FRACTION = 0.60;
    MIN_VALID_PIXELS = 12;
    MIN_YEARLY_COVER = 0.45;

    for s = 1:NS
        dist = dESA(idxESA,s);

        for ir = 1:NR
            rad = RADII(ir);
            roi = dist <= rad;

            stable = roi & sum(isfinite(Sraw),2) >= ceil(STABLE_FRACTION*NY);
            ESA_NPIX(s,ir) = nnz(stable);

            for ky = 1:NY
                good = stable & isfinite(Sraw(:,ky));
                coverage = nnz(good) / max(1,nnz(stable));

                if nnz(good)>=MIN_VALID_PIXELS && coverage>=MIN_YEARLY_COVER
                    ESA_SSS(ky,ir,s) = mean(double(Sraw(good,ky)));
                end
            end
        end
    end

    save(inputFile,'cellDistance','cellArea','ESA_SSS','ESA_NPIX', ...
        'YEARS','SYS','RADII','MONTHS','BATH_MIN','BATH_MAX','ZCAP','SREF');
else
    data = load(inputFile);
    assert(isequal(data.YEARS,YEARS) && isequal(data.MONTHS,MONTHS) && ...
        isequal(data.RADII,RADII) && isequal(data.SYS,SYS) && ...
        data.BATH_MIN==BATH_MIN && data.BATH_MAX==BATH_MAX && ...
        data.ZCAP==ZCAP && data.SREF==SREF,'Rebuild after changing domain settings.');
    cellDistance = data.cellDistance;
    cellArea = data.cellArea;
    ESA_SSS = data.ESA_SSS;
    ESA_NPIX = data.ESA_NPIX;
end

AREAS = nan(NS,NR);      % m^2
NPIX  = zeros(NS,NR);    % number of stable TOPAZ cells

for s = 1:NS
    for ir = 1:NR
        use = cellDistance{s} <= RADII(ir);
        NPIX(s,ir) = nnz(use);
        AREAS(s,ir) = sum(cellArea{s}(use));
    end
end

%% 5. Compute RMS difference relative to 450-km reference radius
iref = find(RADII==BASE_RADIUS,1);
assert(~isempty(iref),'BASE_RADIUS not found in RADII.');

SSS_RMS = nan(NS,NR);

for s = 1:NS
    base = ESA_SSS(:,iref,s);

    for ir = 1:NR
        cur = ESA_SSS(:,ir,s);
        good = isfinite(base) & isfinite(cur);

        if nnz(good)>=4 && std(base(good))>1e-12 && std(cur(good))>1e-12
            zBase = (base(good)-mean(base(good))) ./ std(base(good));
            zCur  = (cur(good)-mean(cur(good)))  ./ std(cur(good));
            SSS_RMS(s,ir) = sqrt(mean((zCur - zBase).^2));
        else
            SSS_RMS(s,ir) = NaN;
        end
    end
end

systems = repmat(string(SYS(:)),NR,1);
radii = repelem(RADII(:),NS);
sensitivity = table(systems,radii,NPIX(:),AREAS(:)/1e6,ESA_NPIX(:),SSS_RMS(:), ...
    'VariableNames',{'System','Radius_km','TOPAZ_cells','Area_km2','ESA_pixels','SSS_RMSD_z'});
writetable(sensitivity,fullfile(cfg.outputRoot,'FigureA1_sensitivity.csv'));

%% 6. Plot figure: 1 x 3
fig = figure('Color','w','Renderer','painters', ...
    'Units','centimeters','Position',[2 2 18.0 6.9]);

ax = gobjects(1,3);
ax(1)=axes('Parent',fig,'Units','normalized','Position',[.065 .26 .255 .60]);
ax(2)=axes('Parent',fig,'Units','normalized','Position',[.390 .26 .255 .60]);
ax(3)=axes('Parent',fig,'Units','normalized','Position',[.715 .26 .255 .60]);

ink        = [43 53 61]/255;
muted      = [112 121 128]/255;
gridColour = [205 211 215]/255;
markers    = {'o','s','^','d'};

for j = 1:3
    hold(ax(j),'on');
    set(ax(j), ...
        'FontName','Arial','FontSize',8.5, ...
        'Box','off','TickDir','out','TickLength',[.015 .015], ...
        'LineWidth',0.8,'XColor',ink,'YColor',ink, ...
        'GridColor',gridColour,'GridAlpha',0.40, ...
        'Layer','top');
    grid(ax(j),'on');

    xline(ax(j),BASE_RADIUS,'--','Color',muted, ...
        'LineWidth',1.0,'HandleVisibility','off');

    xlim(ax(j),[335 615]);
    xticks(ax(j),RADII);

    xlabel(ax(j),'Outer radius (km)', ...
        'FontName','Arial','FontSize',8.8,'Color',ink);
end

% (a) Shelf area
for s = 1:NS
    plot(ax(1),RADII,AREAS(s,:)/1e9,'-', ...
        'Color',COLORS(s,:), ...
        'LineWidth',1.5, ...
        'Marker',markers{s}, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:), ...
        'MarkerSize',5.0);
end

% (b) SSS pixels
for s = 1:NS
    plot(ax(2),RADII,ESA_NPIX(s,:),'-', ...
        'Color',COLORS(s,:), ...
        'LineWidth',1.5, ...
        'Marker',markers{s}, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:), ...
        'MarkerSize',5.0);
end

% (c) September SSS RMSD relative to 450 km
for s = 1:NS
    plot(ax(3),RADII,SSS_RMS(s,:),'-', ...
        'Color',COLORS(s,:), ...
        'LineWidth',1.5, ...
        'Marker',markers{s}, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:), ...
        'MarkerSize',5.0);
end

% Panel labels
panelTag = {'(a)','(b)','(c)'};
for j = 1:3
    text(ax(j),-0.04,1.04,panelTag{j}, ...
        'Units','normalized', ...
        'FontName','Arial','FontSize',10.5, ...
        'FontWeight','bold','Color',ink, ...
        'VerticalAlignment','bottom','Clipping','off');
end

% Y labels
ylabel(ax(1),'Shelf area (10^3 km^2)', ...
    'FontName','Arial','FontSize',8.8,'Color',ink);

% Display area directly in 10^3 km^2 without an automatic exponent.
% AREAS is in m^2 and is divided by 1e9 in the plotting command above.
ax(1).YAxis.Exponent = 0;
ylim(ax(1),[0 600]);
yticks(ax(1),0:100:600);

ylabel(ax(2),'SSS pixels', ...
    'FontName','Arial','FontSize',8.8,'Color',ink);

ylabel(ax(3),'SSS RMSD (z)', ...
    'FontName','Arial','FontSize',8.8,'Color',ink);

% Panel (c) starts from 0
vals = SSS_RMS(:);
vals = vals(isfinite(vals));
if isempty(vals)
    ylim(ax(3),[0 1]);
else
    ylim(ax(3),[0 max(0.05,1.12*max(vals))]);
end

% text(ax(3),0.98,0.92,'0 = identical to 450 km', ...
%     'Units','normalized', ...
%     'HorizontalAlignment','right', ...
%     'FontName','Arial','FontSize',7.8, ...
%     'Color',muted);

% Shared legend beneath all panels
hKey = gobjects(1,NS);
for s = 1:NS
    hKey(s)=plot(ax(1),nan,nan,'-', ...
        'Color',COLORS(s,:), ...
        'LineWidth',1.5, ...
        'Marker',markers{s}, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',COLORS(s,:), ...
        'MarkerSize',5.0);
end

lg = legend(ax(1),hKey,SHORT, ...
    'Orientation','horizontal', ...
    'NumColumns',4, ...
    'Box','off', ...
    'FontName','Arial', ...
    'FontSize',8.0);
lg.Units='normalized';
lg.Position=[0.16 0.03 0.68 0.06];
try
    lg.ItemTokenSize=[16 8];
catch
end

exportPaperPng(fig,mfilename,false);
end

%% ========================================================================
% Local functions
% ========================================================================

function fn = findSeptemberESA(folder,yr)
    yrFolder = fullfile(folder,sprintf('%04d',yr));
    ff = dir(fullfile(yrFolder,sprintf('*-%04d0915-fv5.5.nc',yr)));
    if isempty(ff)
        ff = dir(fullfile(yrFolder,sprintf('*-%04d0915-*.nc',yr)));
    end
    assert(numel(ff)==1, ...
        'Expected exactly one ESA CCI September file for %d in %s',yr,yrFolder);
    fn = fullfile(ff(1).folder,ff(1).name);
end

function fn = findOriginalTOPAZ(folder,yr,mo)
    ff = dir(fullfile(folder,sprintf('%04d',yr), ...
        sprintf('*_%04d%02d15_*.nc',yr,mo)));
    assert(numel(ff)==1,'Missing or duplicate TOPAZ file for %d-%02d',yr,mo);
    fn = fullfile(ff(1).folder,ff(1).name);

    t = double(ncread(fn,'time'));
    dt = datetime(1950,1,1) + hours(t(1));
    assert(year(dt)==yr && month(dt)==mo,'TOPAZ file date mismatch: %s',fn);
end

function d = gcKm(lon,lat,lon0,lat0)
    dl = mod(lon-lon0+180,360)-180;
    h  = sind((lat-lat0)/2).^2 + cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d  = 2*6371*asin(sqrt(max(0,min(1,h))));
end

function S = readSalinity(fn,ix,iy,nz)
    S = double(ncread(fn,'so',[ix(1) iy(1) 1 1], ...
        [numel(ix) numel(iy) nz 1]));
    S = reshape(S,numel(ix),numel(iy),nz);
    S(~isfinite(S) | abs(S)>1e10) = NaN;
end

function f = integrateFWC(S,Z,H,wet,Sref)
    [nx,ny,nz] = size(S);
    f = zeros(nx,ny);

    bad = wet & (~isfinite(S(:,:,1)) | S(:,:,1)<0 | S(:,:,1)>45);

    for k = 1:nz-1
        dz = max(0, min(H,Z(k+1)) - Z(k));

        active = wet & dz>1e-8;
        full   = active & H>=Z(k+1)-1e-8;
        part   = active & ~full;

        a = S(:,:,k);
        b = S(:,:,k+1);

        va = isfinite(a) & a>=0 & a<=45;
        vb = isfinite(b) & b>=0 & b<=45;

        bad = bad | (full & ~(va & vb)) | (part & ~va);

        ok = full & va & vb;
        f(ok) = f(ok) + (1 - (a(ok)+b(ok))/(2*Sref)) .* dz(ok);

        ok = part & va;
        f(ok) = f(ok) + (1 - a(ok)/Sref) .* dz(ok);
    end

    f(~(wet & ~bad & H>0)) = NaN;
end
