function FigureA2_DischargeAndSalinity()
% Figure A2. Annual river input and September salinity for four systems.
% Descriptive fits use the annual anomalies and quality masks from 2010–2023.
cfg = openresearch_config();
inputFile = fullfile(cfg.processedRoot,'FigureA2.mat');
YEARS=(2010:2023)'; NY=numel(YEARS);
RADIUS_KM=450;
STABLE_FRACTION=0.60;
MIN_VALID_PIXELS=12;
MIN_YEARLY_COVER=0.45;

SYSTEMS={'Mackenzie-Beaufort','Kolyma-East Siberian', ...
         'Lena-Laptev','Ob-Yenisei-Kara'};
DISPLAY_SYSTEMS={'Mackenzie–Beaufort','Kolyma–East Siberian', ...
                 'Lena–Laptev','Ob–Yenisei–Kara'};
RIVER_GROUPS={1,3,4,[5 6]};
MOUTH_LON=[-136.5,160,130,80,70];
MOUTH_LAT=[69.5,70,72,73,73];
COLORS=[48 107 149;200 113 76;100 150 135;151 128 171]/255;
INK=[39 49 57]/255;
MUTED=[101 111 120]/255;
GRID=[221 225 228]/255;

if cfg.rebuild
    RIVER = cfg.dailyDischargeMat;
    ESA_DIR = cfg.esaDir;
    assert(isfile(RIVER),'Unified daily discharge.mat not found: %s',RIVER);
    assert(isfolder(ESA_DIR),'ESA CCI directory missing: %s',ESA_DIR);

    %% 2. Read unified daily ArcticGRO discharge.mat and derive monthly volumes
    % Primary policy follows the Phase-2 audit:
    % - retain all finite, nonnegative daily observations irrespective of A/P/blank flag;
    % - do not interpolate missing days and do not rescale incomplete months;
    % - monthly coverage = valid daily observations / calendar days;
    % - use a May-August annual total only when all four months have 100% coverage.
    % Flag codes are retained as provenance and are NOT used to filter the primary series.

    D=load(RIVER,'date','discharge','river_names','flag_code','flag_legend', ...
        'discharge_units','data_period','study_period','source');
    assert(isfield(D,'date') && isfield(D,'discharge'), ...
        'discharge.mat must contain date and discharge variables');

    if isdatetime(D.date)
        dateDaily=D.date(:);
    else
        dateDaily=datetime(double(D.date(:)),'ConvertFrom','datenum');
    end
    Qdaily=double(D.discharge);
    assert(size(Qdaily,1)==numel(dateDaily) && size(Qdaily,2)==6, ...
        'Unexpected daily discharge dimensions; expected [daily records x 6 rivers].');
    assert(all(~isnat(dateDaily)), 'Daily date vector contains invalid dates.');
    assert(all(diff(dateDaily)>days(0)), ...
        'Daily dates are not strictly increasing or contain duplicates.');
    if any(diff(dateDaily)~=days(1))
        warning(['Daily date sequence contains gaps. Monthly coverage will identify ' ...
            'incomplete months; no missing values will be imputed or rescaled.']);
    end

    if isfield(D,'river_names')
        actual=lower(strtrim(string(D.river_names(:))));
        expected=lower(["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"]);
        assert(isequal(actual,expected), ...
            'Unexpected river order in discharge.mat; check RIVER_GROUPS.');
    end
    if isfield(D,'flag_code')
        assert(isequal(size(D.flag_code),size(Qdaily)), ...
            'flag_code dimensions do not match daily discharge matrix.');
    end

    % Derive the complete monthly adapter in memory. This reproduces the
    % Phase-2 calculation: sum finite, nonnegative daily Q * 86400 / 1e9.
    ADAPTER_YEARS=(2010:2023)';
    NAD=numel(ADAPTER_YEARS);
    MONTHLY_VOLUME_KM3=nan(NAD,12,6);
    MONTHLY_COVERAGE=nan(NAD,12,6);
    MONTHLY_VALID_DAYS=zeros(NAD,12,6);
    MONTHLY_CALENDAR_DAYS=zeros(NAD,12,6);

    for iy=1:NAD
        yy=ADAPTER_YEARS(iy);
        for mm=1:12
            monthMask=year(dateDaily)==yy & month(dateDaily)==mm;
            nCalendar=datenum(yy,mm+1,1)-datenum(yy,mm,1);
            for rr=1:6
                valid=monthMask & isfinite(Qdaily(:,rr)) & Qdaily(:,rr)>=0;
                nValid=nnz(valid);
                MONTHLY_VALID_DAYS(iy,mm,rr)=nValid;
                MONTHLY_CALENDAR_DAYS(iy,mm,rr)=nCalendar;
                MONTHLY_COVERAGE(iy,mm,rr)=nValid/nCalendar;
                MONTHLY_VOLUME_KM3(iy,mm,rr)= ...
                    sum(Qdaily(valid,rr))*86400/1e9;
            end
        end
    end

    % Aggregate the five rivers into the four river-shelf systems.
    % Kara is the sum of Yenisei and Ob; Yukon is not part of this study.
    Q=nan(NY,4);
    for iy=1:NY
        row=find(ADAPTER_YEARS==YEARS(iy),1);
        if isempty(row),continue;end
        for ss=1:4
            v=reshape(MONTHLY_VOLUME_KM3(row,5:8,RIVER_GROUPS{ss}),4,[]);
            c=reshape(MONTHLY_COVERAGE(row,5:8,RIVER_GROUPS{ss}),4,[]);
            if all(isfinite(v(:))) && all(v(:)>=0) && ...
               all(isfinite(c(:))) && all(c(:)>=1-1e-12)
                Q(iy,ss)=sum(v(:));
            end
        end
    end

    %% 3. ESA CCI September SSS: read every original yearly NetCDF
    S=readOriginalSeptember(ESA_DIR,YEARS,MOUTH_LON,MOUTH_LAT,RADIUS_KM);
    A=double(S.sss); % [unionPixels, year]
    assert(size(A,2)==NY && size(S.roi,2)==4, ...
           'Unexpected ESA data array dimensions');

    % September anomaly at each ESA pixel relative to 2010-2023 pixel climatology.
    % This is DESCRIPTIVE (not cross-validated), as in original fourbasin_pheno.
    CLIM=mean(A,2,'omitnan');
    Y=nan(NY,4);
    COVERAGE=nan(NY,4);
    VALID_PIXELS=zeros(NY,4);
    N_REFERENCE=zeros(1,4);
    for s=1:4
        stableMask=S.roi(:,s) & ...
            sum(isfinite(A),2)>=ceil(STABLE_FRACTION*NY);
        N_REFERENCE(s)=nnz(stableMask);
        assert(N_REFERENCE(s)>=MIN_VALID_PIXELS, ...
            'Fewer than %d stable ESA pixels in %s',MIN_VALID_PIXELS,SYSTEMS{s});
        for iy=1:NY
            ok=stableMask & isfinite(A(:,iy)) & isfinite(CLIM);
            VALID_PIXELS(iy,s)=nnz(ok);
            COVERAGE(iy,s)=nnz(ok)/N_REFERENCE(s);
            if VALID_PIXELS(iy,s)>=MIN_VALID_PIXELS && ...
               COVERAGE(iy,s)>=MIN_YEARLY_COVER
                Y(iy,s)=mean(A(ok,iy)-CLIM(ok));
            end
        end
        fprintf('%s: stable pixels = %d, usable years = %d\n', ...
            SYSTEMS{s},N_REFERENCE(s),nnz(isfinite(Q(:,s))&isfinite(Y(:,s))));
    end

    save(inputFile,'Q','Y','COVERAGE','VALID_PIXELS','N_REFERENCE', ...
        'YEARS','SYSTEMS','RADIUS_KM','STABLE_FRACTION','MIN_VALID_PIXELS','MIN_YEARLY_COVER');
else
    data = load(inputFile);
    assert(isequal(data.YEARS,YEARS) && isequal(data.SYSTEMS,SYSTEMS) && ...
        data.RADIUS_KM==RADIUS_KM && data.STABLE_FRACTION==STABLE_FRACTION && ...
        data.MIN_VALID_PIXELS==MIN_VALID_PIXELS && data.MIN_YEARLY_COVER==MIN_YEARLY_COVER, ...
        'Rebuild after changing domain or coverage settings.');
    Q = data.Q;
    Y = data.Y;
    COVERAGE = data.COVERAGE;
    VALID_PIXELS = data.VALID_PIXELS;
    N_REFERENCE = data.N_REFERENCE;
end

%% 4. Descriptive statistics and full annual QC tables
STATS=table();
ANNUAL=table();
for s=1:4
    ok=isfinite(Q(:,s)) & isfinite(Y(:,s));
    n=nnz(ok); r=NaN; p=NaN;
    if n>=4 && std(Q(ok,s))>0 && std(Y(ok,s))>0
        CC=corrcoef(Q(ok,s),Y(ok,s));
        r=CC(1,2);
        tt=r*sqrt((n-2)/max(eps,1-r^2));
        p=betainc((n-2)/(n-2+tt^2),(n-2)/2,0.5);
    end
    STATS=[STATS;table(string(SYSTEMS{s}),n,r,p, ...
        N_REFERENCE(s),RADIUS_KM,STABLE_FRACTION,MIN_YEARLY_COVER, ...
        'VariableNames',{'System','N_Years','PearsonR','P_TwoSided_Uncorrected', ...
        'ReferencePixels','Radius_km','StableFraction','MinAnnualCoverage'})]; %#ok<AGROW>
    ANNUAL=[ANNUAL;table(repmat(string(SYSTEMS{s}),NY,1), ...
        YEARS,Q(:,s),Y(:,s),COVERAGE(:,s),VALID_PIXELS(:,s), ...
        repmat(N_REFERENCE(s),NY,1), ...
        'VariableNames',{'System','Year','MayAugInput_km3', ...
        'SeptemberSSSAnomaly_PSU','YearCoverage','ValidPixels', ...
        'ReferencePixels'})]; %#ok<AGROW>
end

writetable(ANNUAL,fullfile(cfg.outputRoot,'FigureA2_annual.csv'));
writetable(STATS,fullfile(cfg.outputRoot,'FigureA2_statistics.csv'));

%% 5. Publication figure: balanced 2 x 2 layout
% Top row: no x-axis labels (shared by the bottom row).
% Legend: inside the upper-right corner of panel (a).
fig=figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[2 2 18.2 13.2]);

% Wider vertical separation prevents upper-row tick labels and lower-row
% panel headings from colliding. The bottom margin is reserved for x labels.
POS=[.105 .585 .350 .285; ... % (a) upper left
     .560 .585 .350 .285; ... % (b) upper right
     .105 .165 .350 .285; ... % (c) lower left
     .560 .165 .350 .285];  % (d) lower right

axs=gobjects(4,1);
for s=1:4
    axs(s)=axes('Parent',fig,'Units','normalized','Position',POS(s,:));
    ax=axs(s);
    hold(ax,'on');
    ok=isfinite(Q(:,s)) & isfinite(Y(:,s));
    x=Q(ok,s); y=Y(ok,s);

    % Confidence band and regression line are drawn before the observations.
    if numel(x)>=3 && std(x)>0 && std(y)>0
        plotLinearFitCI(ax,x,y,COLORS(s,:));
    end
    scatter(ax,x,y,38,'o','filled', ...
        'MarkerFaceColor',COLORS(s,:),'MarkerEdgeColor','w', ...
        'LineWidth',.55,'MarkerFaceAlpha',.92);

    if ~isempty(x)
        xpad=max(.09*(max(x)-min(x)),1);
        ypad=max(.16*(max(y)-min(y)),.30);
        xlim(ax,[min(x)-xpad,max(x)+xpad]);
        ylim(ax,[min([y;0])-ypad,max([y;0])+ypad]);
    end
    h0=yline(ax,0,':','Color',[.58 .65 .70],'LineWidth',.85);
    h0.HandleVisibility='off';

    set(ax,'FontName','Arial','FontSize',8.0,'LineWidth',.8, ...
        'TickDir','out','Box','off','GridColor',GRID,'GridAlpha',.32, ...
        'XColor',INK,'YColor',INK,'Layer','top');
    grid(ax,'on');

    % Only the bottom row carries x-axis labels.
    if s<=2
        xlabel(ax,'');
        set(ax,'XTickLabel',[]);
    else
        xlabel(ax,'May–August river input (km^3)', ...
            'FontName','Arial','FontSize',8.2,'Color',INK);
    end
    ylabel(ax,'September SSS anomaly (PSU)', ...
        'FontName','Arial','FontSize',8.2,'Color',INK);

    % Panel heading sits above each axes, with sufficient row separation.
    text(ax,.00,1.045,sprintf('(%c) %s',char('a'+s-1),DISPLAY_SYSTEMS{s}), ...
        'Units','normalized','FontName','Arial','FontSize',8.8, ...
        'FontWeight','bold','Color',INK,'Clipping','off', ...
        'VerticalAlignment','bottom');

    pval=STATS.P_TwoSided_Uncorrected(s);
    if isnan(pval)
        ptxt='p = NA';
    elseif pval<0.001
        ptxt='p < 0.001';
    else
        ptxt=sprintf('p = %.3f',pval);
    end
    text(ax,.97,.045,sprintf('n = %d   r = %+.2f\n%s', ...
        STATS.N_Years(s),STATS.PearsonR(s),ptxt), ...
        'Units','normalized','FontName','Arial','FontSize',7.5, ...
        'HorizontalAlignment','right','VerticalAlignment','bottom', ...
        'Color',MUTED,'BackgroundColor','w','Margin',1.2);
end

% Compact legend placed inside the upper-right of panel (a).
% Dummy handles are attached to panel (a), avoiding any overlay axes.
hFit=plot(axs(1),nan,nan,'-','Color',INK,'LineWidth',1.35);
hCI=patch(axs(1),nan,nan,[.55 .60 .64], ...
    'FaceAlpha',.18,'EdgeColor','none');
lg=legend(axs(1),[hFit hCI], ...
    {'Linear fit','95% CI'}, ...
    'Location','northeast','Orientation','vertical', ...
    'Box','off','FontName','Arial','FontSize',7.0);
try
    lg.ItemTokenSize=[13 7];
catch
end

% Keep panel positions fixed after legend creation.
axs(1).Position=POS(1,:);
exportPaperPng(fig,mfilename,false);
end

%% Local function: original monthly ESA CCI NetCDF only
function S=readOriginalSeptember(folder,years,mlon,mlat,radius)
    first=dir(fullfile(folder,'2010','*-20100915-fv5.5.nc'));
    assert(numel(first)==1, ...
        'Expected one 2010 September ESA CCI fv5.5 file (check product version)');
    f=fullfile(first(1).folder,first(1).name);
    lon=double(ncread(f,'lon'));lat=double(ncread(f,'lat'));
    assert(isequal(size(lon),size(lat)),'ESA grid longitude/latitude mismatch');
    [nx,ny]=size(lon);
    roiFull=false(nx,ny,4);
    for s=1:3
        roiFull(:,:,s)=withinDistanceKm(lon,lat,mlon(s),mlat(s),radius);
    end
    roiFull(:,:,4)=withinDistanceKm(lon,lat,mlon(4),mlat(4),radius) | ...
                  withinDistanceKm(lon,lat,mlon(5),mlat(5),radius);
    ids=find(any(roiFull,3)&isfinite(lon)&isfinite(lat));
    S.lon=lon(ids);S.lat=lat(ids);
    S.roi=false(numel(ids),4);
    for s=1:4
        tmp=roiFull(:,:,s);S.roi(:,s)=tmp(ids);
    end
    S.sss=nan(numel(ids),numel(years),'single');
    for iy=1:numel(years)
        yy=years(iy);
        ff=dir(fullfile(folder,sprintf('%04d',yy), ...
            sprintf('*-%04d0915-fv5.5.nc',yy)));
        if numel(ff)~=1
            warning('ESA CCI September %d: missing/ambiguous fv5.5 NetCDF',yy);
            continue;
        end
        fn=fullfile(ff(1).folder,ff(1).name);
        t=double(ncread(fn,'time'));
        dt=datetime(1970,1,1)+days(t(1));
        assert(year(dt)==yy&&month(dt)==9, ...
            'Wrong date in ESA NetCDF file: %s',fn);
        z=reshape(double(ncread(fn,'sss')),nx,ny);
        q1=reshape(double(ncread(fn,'sss_qc')),nx,ny);
        q2=reshape(double(ncread(fn,'isc_qc')),nx,ny);
        q3=reshape(double(ncread(fn,'lsc_qc')),nx,ny);
        good=isfinite(z)&z>=0&z<=45&q1==0&q2==0&q3==0;
        v=z(ids);v(~good(ids))=NaN;
        S.sss(:,iy)=single(v);
        fprintf('ESA CCI %04d September: valid union pixels %d\n',yy,nnz(isfinite(v)));
    end
end

function ok=withinDistanceKm(lon,lat,x,y,radius)
    dlon=mod(lon-x+180,360)-180;
    a=sind((lat-y)/2).^2+cosd(lat).*cosd(y).*sind(dlon/2).^2;
    ok=2*6371*asin(sqrt(min(1,max(0,a))))<=radius;
end

function plotLinearFitCI(ax,x,y,clr)
    x=double(x(:)); y=double(y(:));
    n=numel(x); df=n-2;
    if n<3 || df<1 || sum((x-mean(x)).^2)<=eps
        return;
    end
    X=[ones(n,1),x];
    b=X\y;
    yfit=X*b;
    SSE=sum((y-yfit).^2);
    s=sqrt(SSE/df);
    xbar=mean(x);
    Sxx=sum((x-xbar).^2);
    xg=linspace(min(x),max(x),150)';
    yg=b(1)+b(2)*xg;
    seMean=s*sqrt(1/n+(xg-xbar).^2/Sxx);
    tcrit=studentTQuantile975(df);
    lo=yg-tcrit*seMean;
    hi=yg+tcrit*seMean;
    patch(ax,[xg;flipud(xg)],[lo;flipud(hi)],clr, ...
        'FaceAlpha',.17,'EdgeColor','none','HandleVisibility','off');
    plot(ax,xg,yg,'-','Color',clr,'LineWidth',1.4, ...
        'HandleVisibility','off');
end

function t=studentTQuantile975(df)
    % Two-sided 95th percentile of Student's t distribution, without
    % requiring the Statistics and Machine Learning Toolbox.
    x=betaincinv(0.05,df/2,0.5);
    t=sqrt(df*(1-x)/x);
end
