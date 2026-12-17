function [Results,fig] = Figure12_Compact(layout)
%FIGURE12_COMPACT Adjusted differences between later and earlier discharge.
% Figure12_Compact() uses the manuscript layout. Figure12_Compact('annotated')
% uses the alternative layout with diagonal labels and an explanatory note.
% Both layouts use the same models, observations and output filenames.
% Units: SSS in PSU, FWV in km^3, HSI in 1e-4 s^-2.
% Estimates are pair means or individual adjusted intercepts, not IQR slopes.
% Stars refer to the contrast itself, not the change vs. the Raw column.
% ChangeCI_low/high are paired year-bootstrap intervals for that change.
% OmitYearMin/Max describe coefficient stability, not predictive accuracy.
if nargin==0, layout='compact'; end
layout=validatestring(layout,{'compact','annotated'});
cfg=openresearch_config();
oldState=rng; restore=onCleanup(@()rng(oldState)); %#ok<NASGU>

% Recalculate matched pairs from the same monthly fields as Figures 5–9.
D=loadShelfData();
YEARS=D.YEARS(:);
NY=numel(YEARS);
SYSTEMS=D.SYSTEMS;
SHORT=D.SHORT;
PAIR5_DATA=D.PAIR5_DATA;
QMONTH=D.QMONTH;
NBOOT=D.NBOOT;
RNG_SEED=D.RNG_SEED;
MIN_PAIR_N=6;
MONTHS_Q=5:8;
N_QMONTH=numel(MONTHS_Q);
assert(isequal(D.TOPAZ_MONTHS(:)',4:9) && ~isempty(PAIR5_DATA), ...
    'Expected April–September shelf observations and 5%% matched pairs.');

% The controls have a shared year and shelf order with ShelfMonthly.mat.
inputFile=fullfile(cfg.processedRoot,'Figure12.mat');
if cfg.rebuild
    buildControls(cfg,D,MONTHS_Q,inputFile);
end
C=load(inputFile);
assert(isequal(C.YEARS,YEARS) && isequal(C.SYSTEMS,SYSTEMS) && ...
    isequal(C.MONTHS_Q,MONTHS_Q),'Inconsistent control coordinates.');
assert(isequal(size(C.WIND_RAD),[NY N_QMONTH numel(SYSTEMS)]) && ...
    isequal(size(C.WIND_TAN),size(C.WIND_RAD)) && ...
    isequal(size(C.MaySIC),[NY numel(SYSTEMS)]) && ...
    isequal(size(C.MayMLD),size(C.MaySIC)),'Unexpected environmental control dimensions.');
WIND_RAD=C.WIND_RAD;
WIND_TAN=C.WIND_TAN;
MayMLD=C.MayMLD;
MaySIC=C.MaySIC;
N_SYS=numel(SYSTEMS);

% Monthly climatological wind fields across the full 2010-2023 period.
CLIM_RAD = reshape(mean(WIND_RAD,1,'omitnan'),N_QMONTH,N_SYS);
CLIM_TAN = reshape(mean(WIND_TAN,1,'omitnan'),N_QMONTH,N_SYS);

%% Matched mean differences. All six columns use the same complete pairs.
% D = later minus earlier, exactly as Figure 6. Do not subtract May.
% The adjusted value is the intercept in D = a + b*delta(environment).
% Keep the true zero of the pair contrast. Centering delta at its mean
% would instead force every adjusted intercept to equal the raw mean.
% Input season is May-August for both periods. July and August have equal
% weight in the midsummer outcome. The wind anomaly is weighted by Q.
period={'July–August','September'};
names={'SSS','FWV','HSI'}; keys={'SSS','FWV01','HSI15'};
models={'Unadjusted','Radial wind','Tangential wind','May SIC','May MLD','April FWV'};
units={'PSU','km^3','10^{-4} s^{-2}'};
rng(RNG_SEED+4513,'twister');
counts=zeros(NBOOT,NY);
for b=1:NBOOT
    counts(b,:)=accumarray(randi(NY,NY,1),1,[NY 1])';
end
rows=cell(144,19); ix=0;
est=nan(4,6,3,2); star=false(size(est)); missingCI=false(size(est));
for s=1:4
    T=PAIR5_DATA(PAIR5_DATA.SystemIndex==s,:);
    [ok,e]=ismember(T.YearEarlierTiming,YEARS); assert(all(ok));
    [ok,l]=ismember(T.YearLaterTiming,YEARS); assert(all(ok));
    f=QMONTH(:,:,s); f=f./sum(f,2);
    windR=sum(f.*(WIND_RAD(:,:,s)-CLIM_RAD(:,s)'),2);
    windT=sum(f.*(WIND_TAN(:,:,s)-CLIM_TAN(:,s)'),2);
    env=[windR windT MaySIC(:,s)*100 MayMLD(:,s) D.FWV01(:,1,s)];
    Z=env(l,:)-env(e,:);
    Y=nan(height(T),6);
    for j=1:3
        k=keys{j};
        Y(:,j)=(T.(['D_' k '_July'])+T.(['D_' k '_August']))/2;
        Y(:,j+3)=T.(['D_' k '_September']);
    end
    Y(:,[3 6])=1e4*Y(:,[3 6]);
    full=mean(Y,1);
    good=all(isfinite([Y Z]),2);
    n=nnz(good);
    assert(n>=MIN_PAIR_N,'%s: %d complete pairs. Check wind and ocean coverage.',SHORT{s},n);
    e=e(good); l=l(good); Y=Y(good,:); Z=Z(good,:);
    yrs=unique([e;l]); ny=numel(yrs);
    fprintf('%s: %d/%d pairs, %d years\n',SYSTEMS{s},n,height(T),ny);
    if n<height(T), warning('%s: complete-pair baseline differs in coverage from Figure 6.',SHORT{s}); end
    % Resample calendar years, retaining dependence among pairs sharing years.
    W=[ones(1,n);counts(:,e).*counts(:,l);double((yrs~=e') & (yrs~=l'))];
    for h=1:6
        z=[]; supported=true;
        if h>1
            z=Z(:,h-1); supported=min(z)<=0 && max(z)>=0;
            if ~supported
                warning('%s / %s: zero is outside observed control differences. Estimate omitted.',SHORT{s},models{h});
            end
        end
        if supported
            fits=fitMeans12(Y,z,W);
        else
            fits=nan(size(W,1),6);
        end
        if h==1
            base=fits;
            assert(max(abs(base(1,:)-mean(Y,1)))<1e-8);
        end
        for p=1:2
            for j=1:3
                col=3*(p-1)+j; val=fits(1,col);
                draws=fits(2:NBOOT+1,col); nv=nnz(isfinite(draws));
                [lo,hi]=limits12(draws);
                [dl,du]=limits12(draws-base(2:NBOOT+1,col));
                if ~isfinite(val), lo=nan; hi=nan; dl=nan; du=nan; end
                omit=fits(NBOOT+2:end,col); omit=omit(isfinite(omit));
                mn=nan; mx=nan;
                if ~isempty(omit), mn=min(omit); mx=max(omit); end
                est(s,h,j,p)=val;
                star(s,h,j,p)=isfinite(val)&&(lo>0 || hi<0);
                missingCI(s,h,j,p)=isfinite(val)&&~isfinite(lo);
                ix=ix+1;
                rows(ix,:)={SYSTEMS{s},period{p},names{j},models{h},n,ny,full(col),...
                    val,lo,hi,nv,val-base(1,col),dl,du,numel(omit),mn,mx,supported,star(s,h,j,p)};
            end
        end
    end
end
Results=cell2table(rows,'VariableNames',{'System','Period','Outcome','Model','Pairs','Years',...
    'FullSampleMean','Estimate','CI_low','CI_high','ValidBoot','ChangeVsRaw','ChangeCI_low',...
    'ChangeCI_high','ValidOmissions','OmitYearMin','OmitYearMax','ZeroInRange','CIExcludesZero'});
assert(ix==144);
if any(Results.ValidBoot<0.8*NBOOT)
    warning('Some estimates have fewer than 80% valid draws. Inspect Results.ValidBoot.');
end
writetable(Results,fullfile(cfg.outputRoot,'Figure12_AdjustedContrasts.csv'),'Encoding','UTF-8');
fig=heatmap12(est,star,missingCI,SYSTEMS,period,names,units,strcmp(layout,'compact'));
exportPaperPng(fig,mfilename);
end

function A=fitMeans12(Y,z,W)
% Rows: full fit, year bootstrap, leave-one-year-out coefficient checks.
% Unadjusted means need one supported pair. Adjusted fits need at least
% three distinct pairs and a nonconstant environmental contrast.
den=sum(W,2); den(den==0)=nan;
P=W./den; A=P*Y;
if isempty(z), return; end
scale=max(abs(z));
if scale==0, return; end % already equal in every pair
z=z(:)/scale;
mu=P*z; variance=P*(z.^2)-mu.^2;
covar=P*(z.*Y)-mu.*A;
bad=variance<=1e-12 | sum(W>0,2)<3;
variance(bad)=nan;
A=A-(mu./variance).*covar;
if all(isfinite(A(1,:)))
    X=[ones(size(z)) z]; coeff=X\Y;
    assert(norm(A(1,:)-coeff(1,:))<=1e-7*max(1,norm(coeff(1,:))),...
        'Adjusted mean failed the OLS intercept check.');
end
end

function fig=heatmap12(E,S,M,systems,period,names,units,isCompact)
if isCompact
    canvas=[29 13.8]; baseLimit=[2 100 6]; cutoff=.49;
    tickSize=9.1; fontWeight='bold'; textSize=8.5; titleSize=11.2;
    barSize=8.6; unitSize=9.4;
    labels={'Raw',{'Radial','wind'},{'Tang.','wind'},{'May','SIC'},{'May','MLD'},{'April','FWV'}};
else
    canvas=[28 15.5]; baseLimit=[0 0 0]; cutoff=.55;
    tickSize=8; fontWeight='normal'; textSize=7.8; titleSize=10.5;
    barSize=7.5; unitSize=8.5;
    labels={'Raw','Radial wind','Tang. wind','May SIC','May MLD','April FWV'};
end
fig=figure('Color','w','Units','centimeters','Position',[1 1 canvas],...
    'Renderer','painters','Name','Environmental adjustment of matched contrasts','NumberTitle','off');
cmap=divergingMap_F6(201);
for j=1:3
    a=E(:,:,j,:); a=abs(a(isfinite(a)));
    v=max([a(:);.01]); step=10^(floor(log10(v))-1);
    lim=max(baseLimit(j),ceil(v/step)*step);
    for p=1:2
        if isCompact
            pos=[.174+.276*(j-1),.608-.402*(p-1),.258,.323];
        else
            pos=[.169+.278*(j-1),.605-.356*(p-1),.259,.286];
        end
        ax=axes('Parent',fig,'Position',pos);
        X=E(:,:,j,p);
        imagesc(ax,X,'AlphaData',double(isfinite(X)));
        colormap(ax,cmap); caxis(ax,[-lim lim]); hold(ax,'on');
        set(ax,'YDir','reverse','XTick',1:6,'YTick',1:4,'TickLength',[0 0],...
            'XTickLabel',{},'YTickLabel',{},'FontName','Arial','FontSize',tickSize,'FontWeight',fontWeight,...
            'XLim',[.5 6.5],'YLim',[.5 4.5],'Box','on','LineWidth',.65,...
            'Color',[.87 .88 .89],'Layer','top');
        if j==1, yticklabels(ax,strrep(systems,'-','–')); end
        if ~isCompact && p==2, xticklabels(ax,labels); xtickangle(ax,37); end

        for x=1.5:5.5
            xline(ax,x,'w-','LineWidth',1.15);
        end
        xline(ax,1.5,'-','Color',[.29 .32 .36],'LineWidth',.95);
        for y=1.5:3.5, yline(ax,y,'w-','LineWidth',1.15); end
        for s=1:4
            for h=1:6
                u=X(s,h); ink=[.12 .14 .16]; str='NA';
                if isfinite(u)
                    rgb=cmap(101+round(100*u/lim),:);
                    if rgb*[.299;.587;.114]<cutoff, ink=[1 1 1]; end
                    digits=2-(j==2);
                    if abs(u)>=100, digits=0; end
                    if round(u,digits)==0, u=0; end
                    fmts={'%+.0f','%+.1f','%+.2f'}; str=sprintf(fmts{digits+1},u);
                    if S(s,h,j,p), str=[str '*']; elseif M(s,h,j,p), str=[str '?']; end
                end
                text(ax,h,s,str,'FontName','Arial','FontSize',textSize,'FontWeight','bold',...
                    'HorizontalAlignment','center','VerticalAlignment','middle','Color',ink,'Interpreter','none');
            end
        end
        title(ax,sprintf('(%c) %s %s',96+3*(p-1)+j,period{p},names{j}),'FontSize',titleSize,'FontWeight','bold');
        if p==2
            cb=colorbar(ax,'southoutside'); cb.Units='normalized';
            if isCompact
                cb.Position=[pos(1)+.017 .106 pos(3)-.034 .016];
            else
                cb.Position=[pos(1)+.024 .079 pos(3)-.048 .015];
            end
            cb.Ticks=linspace(-lim,lim,5); cb.FontSize=barSize; cb.FontWeight=fontWeight;
            cb.Label.String=units{j}; cb.Label.FontSize=unitSize; cb.Label.FontWeight=fontWeight;
            ax.Position=pos;
            if ~isCompact, continue; end
            for h=1:6
                text(ax,(h-.5)/6,-.124,labels{h},'Units','normalized',...
                    'FontName','Arial','FontSize',8.25,'FontWeight','bold',...
                    'Color',[.12 .14 .16],'Clipping','off','Interpreter','none',...
                    'HorizontalAlignment','center','VerticalAlignment','middle');
            end
        end
    end
end
if ~isCompact
    msg='Later minus earlier   |   Each adjustment uses one variable   |   * 95% CI excludes zero';
    if any(M(:)), msg=[msg '   |   ? CI unavailable']; end
    annotation(fig,'textbox',[.10 .929 .85 .043],'String',msg,'FontName','Arial',...
        'FontSize',9,'HorizontalAlignment','center','EdgeColor','none','Interpreter','none');
end
end

function [lo,hi]=limits12(x)
    lo=nan; hi=nan;
    if nnz(isfinite(x))>=100
        lo=percentile45(x,2.5); hi=percentile45(x,97.5);
    end
end

function q=percentile45(x,p)
    x=sort(double(x(isfinite(x))));
    if isempty(x), q=NaN; return; end
    if numel(x)==1, q=x(1); return; end

    z=1+(numel(x)-1)*p/100;
    lo=floor(z);
    hi=ceil(z);
    if lo==hi
        q=x(lo);
    else
        q=x(lo)+(z-lo)*(x(hi)-x(lo));
    end
end

function cmap = divergingMap_F6(n)
    cNeg=[47 105 148]/255; cMid=[0.985 0.985 0.975]; cPos=[202 105 67]/255;
    n1=floor(n/2); n2=n-n1;
    a=[linspace(cNeg(1),cMid(1),n1)',linspace(cNeg(2),cMid(2),n1)',linspace(cNeg(3),cMid(3),n1)'];
    b=[linspace(cMid(1),cPos(1),n2)',linspace(cMid(2),cPos(2),n2)',linspace(cMid(3),cPos(3),n2)'];
    cmap=[a;b];
end

function buildControls(cfg,D,MONTHS_Q,outFile)
% Form intermediate shelf averages from the same common cells as Figure 5.
YEARS=D.YEARS(:);
NY=numel(YEARS);
SYSTEMS=D.SYSTEMS;
SHORT=D.SHORT;
REG=D.REG;
TOPAZ_DIR=cfg.topazDir;
ERA5_FILE=cfg.windFile;
N_SYS=numel(SYSTEMS);
N_QMONTH=numel(MONTHS_Q);
WIND_BAND_KM = [0 150];             % nearest river-mouth band
MIN_BAND_CELLS = 10;
MIN_BG_COVERAGE = 0.80;
SIC_RANGE = [0 1.05];
MLD_RANGE = [0 5000];

%% May SIC and MLD on the common-cell mask
% These are year-specific basin means. The same fixed cells and area
% weights are used for every year in a given basin.

MayMLD = nan(NY,N_SYS);
MaySIC = nan(NY,N_SYS);
BG_COVERAGE = nan(NY,N_SYS,2);

fprintf('\n============================================================\n');
fprintf('FIGURE 12 | RAW TOPAZ MAY SIC / MLD ENVIRONMENTAL CONTROLS\n');
fprintf('Original TOPAZ folder: %s\n',TOPAZ_DIR);
fprintf('============================================================\n');

for iy = 1:NY
    yr = YEARS(iy);
    fn = locateTOPAZ45(TOPAZ_DIR,yr,5);

    for is = 1:N_SYS
        R = REG(is);
        idsCommon = R.ids(R.common);
        areaCell = double(R.area(idsCommon));
        baseValid = isfinite(areaCell)&areaCell>0;
        totalArea = sum(areaCell(baseValid));

        assert(nnz(baseValid)>=20&&totalArea>0, ...
            'Insufficient common-cell area for %s.',SHORT{is});

        mldGrid = readTOPAZ2D_45(fn,'mlotst',R.ix,R.iy);
        sicGrid = readTOPAZ2D_45(fn,'siconc',R.ix,R.iy);

        mldVals = double(mldGrid(idsCommon));
        sicVals = double(sicGrid(idsCommon));

        validMLD = baseValid & isfinite(mldVals) & ...
            mldVals>=MLD_RANGE(1) & mldVals<=MLD_RANGE(2);
        validSIC = baseValid & isfinite(sicVals) & ...
            sicVals>=SIC_RANGE(1) & sicVals<=SIC_RANGE(2);

        BG_COVERAGE(iy,is,1) = sum(areaCell(validMLD))/totalArea;
        BG_COVERAGE(iy,is,2) = sum(areaCell(validSIC))/totalArea;

        if BG_COVERAGE(iy,is,1)>=MIN_BG_COVERAGE && nnz(validMLD)>=20
            MayMLD(iy,is) = sum(mldVals(validMLD).*areaCell(validMLD))/ ...
                sum(areaCell(validMLD));
        end
        if BG_COVERAGE(iy,is,2)>=MIN_BG_COVERAGE && nnz(validSIC)>=20
            MaySIC(iy,is) = sum(sicVals(validSIC).*areaCell(validSIC))/ ...
                sum(areaCell(validSIC));
        end
    end

    fprintf('  TOPAZ May %04d complete (%d/%d years)\n',yr,iy,NY);
end

%% ERA5 radial and tangential wind components
% Read one monthly slice at a time and average over the 0–150 km band.
eraInfo = ncinfo(ERA5_FILE);
eraNames = string({eraInfo.Variables.Name});
requiredERA = ["longitude","latitude","valid_time","u10","v10"];
for k = 1:numel(requiredERA)
    assert(any(eraNames==requiredERA(k)), ...
        'ERA5 file is missing variable %s.',requiredERA(k));
end

lonERA = double(ncread(ERA5_FILE,'longitude')); lonERA=lonERA(:);
latERA = double(ncread(ERA5_FILE,'latitude'));  latERA=latERA(:);
timeERA = readERA5ValidTime_45(ERA5_FILE,'valid_time');

lonWrap = mod(lonERA+180,360)-180;
[lonERA,ixLon] = sort(lonWrap);
[latERA,ixLat] = sort(latERA);
assert(all(diff(lonERA)>0)&&all(diff(latERA)>0), ...
    'ERA5 coordinates are not strictly increasing after sorting.');

WIND_RAD = nan(NY,N_QMONTH,N_SYS);
WIND_TAN = nan(NY,N_QMONTH,N_SYS);
WIND_COVERAGE = nan(NY,N_QMONTH,N_SYS);

for is = 1:N_SYS
    R = REG(is);
    idsCommon = R.ids(R.common);

    lonCell = mod(double(R.lon(idsCommon))+180,360)-180;
    latCell = double(R.lat(idsCommon));
    areaCell = double(R.area(idsCommon));

    [distMouth,bearing] = nearestMouthGeometry_45( ...
        lonCell,latCell,D.MOUTH_LON{is},D.MOUTH_LAT{is});

    bandMask = distMouth>=WIND_BAND_KM(1) & distMouth<WIND_BAND_KM(2);
    assert(nnz(bandMask)>=MIN_BAND_CELLS, ...
        '%s has fewer than %d common cells in the 0-150 km wind band.', ...
        SHORT{is},MIN_BAND_CELLS);

    % Bearing is clockwise from north, mouth -> shelf cell.
    eRad = sind(bearing);
    nRad = cosd(bearing);
    eTan = cosd(bearing);
    nTan = -sind(bearing);

    bands(is)=struct('lonCell',lonCell,'latCell',latCell,'areaCell',areaCell, ...
        'eRad',eRad,'eTan',eTan,'nRad',nRad,'nTan',nTan,'mask',bandMask); %#ok<AGROW>
end

% Read each monthly wind field once, then sample all four shelves.
for iy = 1:NY
    yr = YEARS(iy);
    for im = 1:N_QMONTH
        mo = MONTHS_Q(im);
        it = find(year(timeERA)==yr & month(timeERA)==mo);
        assert(numel(it)==1, ...
            'Expected one ERA5 record for %04d-%02d; found %d.', ...
            yr,mo,numel(it));

        Ugrid = readERA5GridSlice_45(ERA5_FILE,'u10',it, ...
            numel(lonERA),numel(latERA));
        Vgrid = readERA5GridSlice_45(ERA5_FILE,'v10',it, ...
            numel(lonERA),numel(latERA));

        Ugrid = Ugrid(ixLon,ixLat);
        Vgrid = Vgrid(ixLon,ixLat);

        for is = 1:N_SYS
            B=bands(is);
            lonCell=B.lonCell; latCell=B.latCell; areaCell=B.areaCell;
            bandMask=B.mask;
            eRad=B.eRad; nRad=B.nRad; eTan=B.eTan; nTan=B.nTan;
            uCell = interp2(lonERA,latERA,Ugrid',lonCell,latCell,'linear');
            vCell = interp2(lonERA,latERA,Vgrid',lonCell,latCell,'linear');

            uRad = uCell.*eRad + vCell.*nRad;
            uTan = uCell.*eTan + vCell.*nTan;

            base = bandMask & isfinite(areaCell)&areaCell>0;
            valid = base & isfinite(uRad)&isfinite(uTan);
            coverage = sum(areaCell(valid))/sum(areaCell(base));
            WIND_COVERAGE(iy,im,is) = coverage;

            if coverage>=MIN_BG_COVERAGE && nnz(valid)>=MIN_BAND_CELLS
                w = areaCell(valid);
                WIND_RAD(iy,im,is) = sum(uRad(valid).*w)/sum(w);
                WIND_TAN(iy,im,is) = sum(uTan(valid).*w)/sum(w);
            end
        end
    end

end
for is = 1:N_SYS
    bandMask=bands(is).mask;
    fprintf('%-10s 0-150 km wind cells=%d; median coverage=%.1f%%\n', ...
        SHORT{is},nnz(bandMask),100*median(WIND_COVERAGE(:,:,is),'all','omitnan'));
end

% Winds are in m/s, May mixed layer depth in m and ice concentration as
% a fraction. BG_COVERAGE(:,:,1:2) stores the MLD and SIC area fractions.
save(outFile,'YEARS','MONTHS_Q','SYSTEMS','MayMLD','MaySIC','WIND_RAD', ...
    'WIND_TAN','BG_COVERAGE','WIND_COVERAGE','-v7');
end

function fn=locateTOPAZ45(folder,yr,mo)
    pat=sprintf('*_%04d%02d15_*.nc',yr,mo);
    ff=dir(fullfile(folder,sprintf('%04d',yr),pat));
    assert(numel(ff)==1, ...
        'Missing/duplicate TOPAZ file for %04d-%02d in %s', ...
        yr,mo,fullfile(folder,sprintf('%04d',yr)));
    fn=fullfile(ff(1).folder,ff(1).name);

    try
        tt=double(ncread(fn,'time'));
        if ~isempty(tt)&&isfinite(tt(1))
            dt=datetime(1950,1,1)+hours(tt(1));
            assert(year(dt)==yr&&month(dt)==mo, ...
                'TOPAZ time coordinate mismatch: %s',fn);
        end
    catch ME
        if contains(ME.message,'time coordinate mismatch')
            rethrow(ME);
        end
    end
end

function A=readTOPAZ2D_45(fn,varName,ix,iy)
    info=ncinfo(fn,varName);
    dims=string({info.Dimensions.Name});
    lens=[info.Dimensions.Length];

    ixDim=find(strcmpi(dims,'x'),1);
    iyDim=find(strcmpi(dims,'y'),1);
    itDim=find(strcmpi(dims,'time'),1);

    assert(~isempty(ixDim)&&~isempty(iyDim)&&~isempty(itDim), ...
        '%s must have x,y,time dimensions.',varName);
    assert(numel(dims)==3,'Unexpected extra dimension in TOPAZ %s.',varName);

    st=ones(1,3);
    ct=lens;
    st(ixDim)=ix(1); ct(ixDim)=numel(ix);
    st(iyDim)=iy(1); ct(iyDim)=numel(iy);
    st(itDim)=1;     ct(itDim)=1;

    raw=double(ncread(fn,varName,st,ct));
    raw=reshape(raw,ct);
    raw=permute(raw,[ixDim iyDim itDim]);
    A=reshape(raw,numel(ix),numel(iy));

    A(~isfinite(A)|abs(A)>1e6)=NaN;
    try
        fv=double(ncreadatt(fn,varName,'_FillValue'));
        A(A==fv)=NaN;
    catch
    end
    try
        mv=double(ncreadatt(fn,varName,'missing_value'));
        A(A==mv)=NaN;
    catch
    end
end

function dt=readERA5ValidTime_45(fn,varName)
    t=double(ncread(fn,varName));
    units=string(ncreadatt(fn,varName,'units'));
    tok=regexp(char(units), ...
        'since\s+(\d{4}-\d{2}-\d{2})(?:[ T](\d{2}:\d{2}:\d{2}))?', ...
        'tokens','once');
    assert(~isempty(tok),'Cannot parse ERA5 valid_time units: %s',units);

    datePart=tok{1};
    if numel(tok)>=2&&~isempty(tok{2})
        timePart=tok{2};
    else
        timePart='00:00:00';
    end

    origin=datetime([datePart ' ' timePart], ...
        'InputFormat','yyyy-MM-dd HH:mm:ss','TimeZone','UTC');

    u=lower(char(units));
    if contains(u,'seconds since')
        dt=origin+seconds(t);
    elseif contains(u,'hours since')
        dt=origin+hours(t);
    elseif contains(u,'days since')
        dt=origin+days(t);
    else
        error('Unsupported ERA5 valid_time unit: %s',units);
    end
end

function A=readERA5GridSlice_45(fn,varName,it,nLon,nLat)
    info=ncinfo(fn,varName);
    dims=string({info.Dimensions.Name});
    lens=[info.Dimensions.Length];

    lonDim=find(contains(lower(dims),'longitude')|strcmpi(dims,'lon'),1);
    latDim=find(contains(lower(dims),'latitude')|strcmpi(dims,'lat'),1);
    timeDim=find(strcmpi(dims,'valid_time')|strcmpi(dims,'time'),1);

    assert(~isempty(lonDim)&&~isempty(latDim)&&~isempty(timeDim), ...
        'Cannot identify longitude/latitude/time dimensions for ERA5 %s.',varName);
    assert(numel(dims)==3, ...
        'ERA5 %s has unexpected extra dimensions.',varName);
    assert(lens(lonDim)==nLon&&lens(latDim)==nLat, ...
        'ERA5 coordinates do not match %s.',varName);

    st=ones(1,3);
    ct=lens;
    st(timeDim)=it;
    ct(timeDim)=1;

    raw=double(ncread(fn,varName,st,ct));
    raw=reshape(raw,ct);
    raw=permute(raw,[lonDim latDim timeDim]);
    A=reshape(raw,nLon,nLat);

    A(~isfinite(A)|abs(A)>1e10)=NaN;
    try
        fv=double(ncreadatt(fn,varName,'_FillValue'));
        A(A==fv)=NaN;
    catch
    end
    try
        mv=double(ncreadatt(fn,varName,'missing_value'));
        A(A==mv)=NaN;
    catch
    end
end

function [dmin,bearing]=nearestMouthGeometry_45(lon,lat,mouthLon,mouthLat)
    lon=double(lon(:));
    lat=double(lat(:));
    dmin=inf(size(lon));
    bearing=nan(size(lon));

    for j=1:numel(mouthLon)
        lon0=mouthLon(j);
        lat0=mouthLat(j);
        dl=mod(lon-lon0+180,360)-180;

        hav=sind((lat-lat0)/2).^2 + ...
            cosd(lat).*cosd(lat0).*sind(dl/2).^2;
        d=2*6371*asin(sqrt(max(0,min(1,hav))));

        p1=deg2rad(lat0);
        p2=deg2rad(lat);
        dlr=deg2rad(dl);
        yy=sin(dlr).*cos(p2);
        xx=cos(p1).*sin(p2)-sin(p1).*cos(p2).*cos(dlr);
        brg=atan2d(yy,xx);

        use=d<dmin;
        dmin(use)=d(use);
        bearing(use)=brg(use);
    end
end
