function [D,C] = budgetData(cfg,refresh)
% Inputs shared by Figures 10, 11 and A3. A single pass through TOPAZ
% supplies the three diagnostics, each evaluated on its own stated mask.
file=fullfile(cfg.processedRoot,'Budget.mat');
if cfg.rebuild && (refresh || ~isfile(file))
    R=loadBudgetShelf();
    C=budgetConvergence(R);
    assert(isequal(C.MONTHS,4:9) && isequal(R.TOPAZ_MONTHS,4:9));
    D.YEARS=R.YEARS;
    D.SYSTEMS=R.SYSTEMS;
    D.PAIR5_DATA=R.PAIR5_DATA(:,1:6);
    D.PAIR10_DATA=R.PAIR10_DATA(:,1:6);
    D.SREF=R.SREF;
    D.COMMON_AREA_KM2=R.COMMON_AREA_KM2;
    ny=numel(D.YEARS);
    for s=1:4
        r=R.REG(s); a=double(r.area(r.ids)); a=a(:);
        k=C.TRANSPORT_MASK{s}; i=k(r.ids); i=i(:);
        assert(all(r.common(i)) && nnz(i)==nnz(k));
        D.interior{s}=reshape(a(i)'*double(r.FWC01(i,:))/1000,6,ny)';
        D.discharge{s}=riverTotals(R,s);
        for H=[20 30]
            below=r.Below;
            if H==20, below=r.Below20; end
            j=i & reshape(r.H(r.ids)>=H,[],1) & all(isfinite(below),2);
            assert(nnz(j)>=20,'Insufficient valid deep cells.');
            [upper,lower]=layerVolumes(double(r.FWC01),below,a,j,ny);
            [layers,edges]=salinityLayers(r,j,a,H,ny,upper,lower,R.SREF);
            D.profile(s,H/10-1)=struct('H',H, 'nCells',nnz(j), 'area_km2',sum(a(j)),...
                'upper',upper,'lower',lower,'layers',layers,'edges',edges);
        end
    end
    % Keep derived monthly fields and map coordinates only.
    C=rmfield(C,{'TOPAZ_DIR','BASE_MASK','INTERIOR_MASK','METRIC_H','BATHY','MAP_LIMITS'});
    save(file,'D','C','-v7');
end
data=load(file,'D','C');
D=data.D; C=data.C;
assert(isequal(C.MONTHS,4:9) && isequal(D.YEARS,C.YEARS));
end

function q=riverTotals(D,s)
% Mean cumulative gauge volume over each calendar month, daily midpoints.
R=load(D.RIVER_FILE,'date','discharge'); d=R.date(:);
if ~isdatetime(d), d=datetime(double(d),'ConvertFrom','datenum'); end
u=double(R.discharge); if size(u,1)~=numel(d), u=u'; end
groups={1,3,4,[5 6]}; q=nan(numel(D.YEARS),6);
for y=1:numel(D.YEARS)
 yr=D.YEARS(y); dates=(datetime(yr,4,1):caldays(1):datetime(yr,9,30))';
 [ok,idx]=ismember(dates,dateshift(d,'start','day'));
 v=nan(numel(dates),1); vals=u(idx(ok),groups{s}); vals(vals<0)=nan;
 v(ok)=sum(vals,2)*86400/1e9;
 mm=month(dates); z=sum(v(mm>=5 & mm<=8));
 if isfinite(D.Q_MayAug(y,s)), assert(abs(z-D.Q_MayAug(y,s))<1e-5); end
 % Anchor on May 1, so missing April does not affect May-referenced results.
 for t=4:9
  w=v(mm==t); h=mean(cumsum(w)-0.5*w);
  if t==4, q(y,1)=h-sum(w); else, q(y,t-3)=sum(v(mm>=5 & mm<t))+h; end
 end
end
end

function [V,z]=salinityLayers(r,j,a,H,ny,upper,lower,ref)
% Cellwise linear profile; native intervals split at 10, 15 and H.
% Area means are computed on exactly the same cells as the two FWV bars.
Z=r.Depths(:); z=unique([Z(Z<H);10;15;H]);
h=r.H(r.ids(j)); h=h(:); wt=a(j); wt=wt(:);
V=nan(numel(z)-1,ny,6);
for t=1:ny*6
 p=double(r.Profiles(j,:,t)); p(p<0 | p>45)=nan;
 avg=zeros(numel(z)-1,1);
 for k=1:numel(avg)
  b=find(Z>=z(k+1),1); q=b-1;
  mid=(z(k)+z(k+1))/2;
  v=p(:,q)+(p(:,b)-p(:,q))*((mid-Z(q))/(Z(b)-Z(q)));
  tail=h<Z(b)-1e-8;
  if any(tail)
   assert(q>=2);
   v(tail)=p(tail,q)+(p(tail,q)-p(tail,q-1))*((mid-Z(q))/(Z(q)-Z(q-1)));
  end
  assert(all(isfinite(v)),'Missing values on the common profile mask.');
  avg(k)=sum(v.*wt)/sum(wt);
 end
 iy=ceil(t/6); im=mod(t-1,6)+1; V(:,iy,im)=avg;
 vol=diff(z).*(1-avg/ref)*sum(wt)/1000;
 up=z(2:end)<=10;
 assert(abs(sum(vol(up))-upper(iy,im))<.001 && abs(sum(vol(~up))-lower(iy,im))<.001,...
   'Integrated profile and layer FWV disagree.');
end
end


function [u,d]=layerVolumes(f,below,a,k,ny)
u=nan(ny,6); d=u;
if nnz(k)<20, return; end
u=reshape(a(k)'*f(k,:)/1000,6,ny)';
d=reshape(a(k)'*double(below(k,:))/1000,6,ny)';
end

function DATA = loadBudgetShelf()
% Compute common cells on the April–September grid and define matched years.
cfg = openresearch_config();
RIVER_FILE = cfg.dailyDischargeMat;
TOPAZ_DIR = cfg.topazDir;
testBudgetSlabs();
YEARS = (2010:2023)';
NY = numel(YEARS);

TOPAZ_MONTHS = 4:9;                 % April-September
NM = numel(TOPAZ_MONTHS);
NT = NY*NM;

SYSTEMS = { ...
    'Mackenzie-Beaufort', ...
    'Kolyma-East Siberian', ...
    'Lena-Laptev', ...
    'Ob-Yenisei-Kara'};
SHORT = {'Mackenzie','Kolyma','Lena','Kara'};

% ArcticGRO river order: Mackenzie, Yukon, Kolyma, Lena, Yenisei, Ob.
RIVER_GROUPS = {1,3,4,[5 6]};
MOUTH_LON = {-136.5,160,130,[80 70]};
MOUTH_LAT = {69.5,70,72,[73 73]};

RADIUS_KM = 450;
BATH_MIN = 5;
BATH_MAX = 200;
ZMAX = 50;
SREF = 34.8;

G_GRAV = 9.81;
BETA0 = 7.6e-4;       % PSU^-1
HSI_DEPTH = 15;

Q_MATCH = 0.05;
Q_MATCH_SENS = 0.10;
MAX_YEAR_GAP = 10;

NBOOT = 3000;
OUTCOMES = {'SSS','FWV01','HSI15'};
ALL_MONTHS = {'May','June','July','August','September'};

fprintf('\n============================================================\n');
fprintf('FIGURES 10, 11 AND A3: FRESHWATER TRANSPORT AND STORAGE\n');
fprintf('Raw ArcticGRO + raw TOPAZ | %d-%d | four shelf systems\n', ...
    YEARS(1),YEARS(end));
fprintf('Q match = %.1f%% | max year gap = %d | bootstrap = %d\n', ...
    100*Q_MATCH,MAX_YEAR_GAP,NBOOT);
fprintf('============================================================\n');

%% 1. READ ORIGINAL ARCTICGRO AND CALCULATE MAY-AUGUST TIMING
D = load(RIVER_FILE);
requiredRiver = {'date','discharge','river_names'};
assert(all(isfield(D,requiredRiver)), ...
    'Original ArcticGRO MAT must contain date, discharge and river_names.');

if isdatetime(D.date)
    dateDT = dateshift(D.date(:),'start','day');
else
    dateDT = dateshift(datetime(double(D.date(:)),'ConvertFrom','datenum'), ...
        'start','day');
end

Qdaily = double(D.discharge);
if size(Qdaily,1)~=numel(dateDT) && size(Qdaily,2)==numel(dateDT)
    Qdaily = Qdaily';
end
assert(size(Qdaily,1)==numel(dateDT) && size(Qdaily,2)==6, ...
    'Expected daily discharge as daily records x six ArcticGRO rivers.');

expectedNames = ["Mackenzie";"Yukon";"Kolyma";"Lena";"Yenisei";"Ob"];
if ischar(D.river_names)
    actualNames = strip(string(cellstr(D.river_names)));
else
    actualNames = strip(string(D.river_names(:)));
end
assert(isequal(lower(actualNames(:)),lower(expectedNames(:))), ...
    'ArcticGRO river order differs from the established order.');

Qmonthly = nan(NY,4,6);       % year x May-August x river (km3)
Qcomplete = false(NY,4,6);

for iy = 1:NY
    for im = 1:4
        mo = im+4;             % May-August
        [v,complete] = monthlyVolumeFromDaily_F56(dateDT,Qdaily,YEARS(iy),mo);
        Qmonthly(iy,im,:) = reshape(v,1,1,6);
        Qcomplete(iy,im,:) = reshape(complete,1,1,6);
    end
end

Q_MayAug = nan(NY,4);
TimingCentroidMonth = nan(NY,4);
TimingCentroidDays = nan(NY,4);

for is = 1:4
    rivers = RIVER_GROUPS{is};
    for iy = 1:NY
        q4 = reshape(sum(Qmonthly(iy,:,rivers),3),1,4);
        complete = reshape(all(Qcomplete(iy,:,rivers),3),1,4);

        if ~all(complete) || any(~isfinite(q4)) || ...
                any(q4<0) || sum(q4)<=0
            continue;
        end

        frac = q4/sum(q4);
        tcMonth = sum((5:8).*frac);

        Q_MayAug(iy,is) = sum(q4);
        TimingCentroidMonth(iy,is) = tcMonth;
        TimingCentroidDays(iy,is) = (tcMonth-5)*30.4375;
    end
end

fprintf('\nARCTICGRO VALID YEARS\n');
for is = 1:4
    fprintf('  %-23s %2d/%d years\n',SYSTEMS{is}, ...
        nnz(isfinite(Q_MayAug(:,is)) & isfinite(TimingCentroidDays(:,is))),NY);
end

%% 2. BUILD THE PRIMARY 5% Q-MATCHED PAIR COHORT
PAIR5 = buildMatchedPairs_F56( ...
    YEARS,Q_MayAug,TimingCentroidDays,Q_MATCH,MAX_YEAR_GAP,SYSTEMS);
PAIR10 = buildMatchedPairs_F56( ...
    YEARS,Q_MayAug,TimingCentroidDays,Q_MATCH_SENS,MAX_YEAR_GAP,SYSTEMS);
assert(height(PAIR5)>0,'No 5%% Q-matched pairs were found.');
assert(height(PAIR10)>0,'No 10%% Q-matched pairs were found.');

fprintf('\nPRIMARY AND SENSITIVITY Q-MATCHED PAIRS\n');
for is = 1:4
    P = PAIR5(PAIR5.SystemIndex==is,:);
    P10 = PAIR10(PAIR10.SystemIndex==is,:);
    fprintf('  %-23s 5%% n=%2d; 10%% n=%2d | mean Timing gap=%.2f d | mean Q mismatch=%.2f%%\n', ...
        SYSTEMS{is},height(P),height(P10),mean(P.DeltaTiming_days), ...
        mean(P.QMismatch_percent));
    assert(height(P)>=3, ...
        '%s has fewer than three 5%% Q-matched pairs.',SYSTEMS{is});
    assert(height(P10)>=3, ...
        '%s has fewer than three 10%% Q-matched pairs.',SYSTEMS{is});
end

%% 3. READ TOPAZ GRID AND BUILD THE FOUR FIXED SHELF DOMAINS
gridFile = locateTOPAZ_F56(TOPAZ_DIR,YEARS(1),4);
lonAll = double(ncread(gridFile,'longitude'));
latAll = double(ncread(gridFile,'latitude'));
bathAll = double(ncread(gridFile,'model_depth'));
xT = double(ncread(gridFile,'x')); xT = xT(:);
yT = double(ncread(gridFile,'y')); yT = yT(:);
zAll = double(ncread(gridFile,'depth')); zAll = zAll(:);

assert(isequal(size(lonAll),size(latAll),size(bathAll)), ...
    'TOPAZ longitude, latitude and model_depth dimensions do not match.');
assert(isequal(size(lonAll),[numel(xT),numel(yT)]), ...
    'TOPAZ x/y dimensions do not match the horizontal grid.');
assert(all(diff(zAll)>0) && abs(zAll(1))<1e-6, ...
    'Unexpected TOPAZ vertical depth coordinate.');

izHSI = find(zAll>=30,1,'first');
assert(~isempty(izHSI),'TOPAZ depth levels do not reach 30 m.');
Z = zAll(1:izHSI);
NZ = numel(Z);

% Preserve the cell-area approximation used in Figures 4.4.1-4.4.2.
dx_km = abs(median(diff(xT)))*100;
dy_km = abs(median(diff(yT)))*100;
areaAll = dx_km*dy_km.*((1+sind(latAll))/2).^2;

REG = struct([]);
for is = 1:4
    dmin = inf(size(lonAll));
    for j = 1:numel(MOUTH_LON{is})
        dmin = min(dmin,greatCircleKm_F56( ...
            lonAll,latAll,MOUTH_LON{is}(j),MOUTH_LAT{is}(j)));
    end

    wetAll = dmin<=RADIUS_KM & isfinite(bathAll) & ...
        bathAll>=BATH_MIN & bathAll<=BATH_MAX & ...
        isfinite(lonAll) & isfinite(latAll) & ...
        isfinite(areaAll) & areaAll>0;

    [ii,jj] = find(wetAll);
    assert(~isempty(ii),'No TOPAZ shelf cells found for %s.',SYSTEMS{is});

    ix = min(ii):max(ii);
    iy = min(jj):max(jj);

    REG(is).ix = ix;
    REG(is).iy = iy;
    REG(is).lon = lonAll(ix,iy);
    REG(is).lat = latAll(ix,iy);
    REG(is).wet = wetAll(ix,iy);
    REG(is).ids = find(REG(is).wet);
    REG(is).H = min(bathAll(ix,iy),ZMAX);
    REG(is).area = areaAll(ix,iy);

    nCell = numel(REG(is).ids);
    REG(is).SSS0 = nan(nCell,NT,'single');
    REG(is).FWC01 = nan(nCell,NT,'single');
    REG(is).Depths=Z(:);
    REG(is).Profiles=nan(nCell,NZ,NT,'single');
    REG(is).Below20 = nan(nCell,NT,'single');
    REG(is).Below = nan(nCell,NT,'single');
    REG(is).HSI15 = nan(nCell,NT,'single');

    fprintf('  %-23s cropped wet cells=%d\n',SYSTEMS{is},nCell);
end

%% 4. READ ORIGINAL TOPAZ SALINITY AND CALCULATE SSS, FWC AND HSI
fprintf('\nREADING ORIGINAL TOPAZ SALINITY AND CALCULATING OCEAN FIELDS\n');

t = 0;
for iy = 1:NY
    for im = 1:NM
        t = t+1;
        mo = TOPAZ_MONTHS(im);
        ncFile = locateTOPAZ_F56(TOPAZ_DIR,YEARS(iy),mo);

        for is = 1:4
            sal = readTOPAZcube_F56( ...
                ncFile,'so',REG(is).ix,REG(is).iy,NZ);

            f01 = calcFWCSlabLinearBottom_F56( ...
                sal,Z,REG(is).H,REG(is).wet,0,10,SREF);
            hsi15 = calcHSI15_F56( ...
                sal,Z,REG(is).H,REG(is).wet,G_GRAV,BETA0,HSI_DEPTH);

            ids = REG(is).ids;
            salFlat = reshape(sal,[],NZ);
            REG(is).Profiles(:,:,t)=single(salFlat(ids,:));
            sss = salFlat(ids,1);
            sss(~isfinite(sss) | sss<0 | sss>45) = NaN;

            REG(is).SSS0(:,t) = single(sss);
            REG(is).FWC01(:,t) = single(f01(ids));
            below=calcFWCSlabLinearBottom_F56(sal,Z,REG(is).H,REG(is).wet,10,30,SREF);
            b20=calcFWCSlabLinearBottom_F56(sal,Z,REG(is).H,REG(is).wet,10,20,SREF);
            REG(is).Below20(:,t)=single(b20(ids));
            REG(is).Below(:,t)=single(below(ids));
            REG(is).HSI15(:,t) = single(hsi15(ids));
        end
    end
    fprintf('  TOPAZ %04d complete (%d/%d years)\n',YEARS(iy),iy,NY);
end

%% 5. FIXED COMMON MASK AND AREA-WEIGHTED REGIONAL MONTHLY SERIES
% The same cells are retained for all 84 months and all three diagnostics.
SSS = nan(NY,NM,4);
FWV01 = nan(NY,NM,4);
HSI15 = nan(NY,NM,4);
COMMON_CELL_COUNT = zeros(4,1);
COMMON_AREA_KM2 = nan(4,1);

for is = 1:4
    common = all(isfinite(double(REG(is).SSS0)),2) & ...
             all(isfinite(double(REG(is).FWC01)),2) & ...
             all(isfinite(double(REG(is).HSI15)),2);

    REG(is).common = common;
    COMMON_CELL_COUNT(is) = nnz(common);

    ids = REG(is).ids;
    aAll = double(REG(is).area(ids));
    a = aAll(common);
    COMMON_AREA_KM2(is) = sum(a);

    assert(COMMON_CELL_COUNT(is)>=20, ...
        '%s has fewer than 20 common cells; inspect TOPAZ coverage.',SYSTEMS{is});

    for iy = 1:NY
        for im = 1:NM
            it = (iy-1)*NM+im;
            f = double(REG(is).FWC01(common,it));
            ss = double(REG(is).SSS0(common,it));
            hs = double(REG(is).HSI15(common,it));

            valid = isfinite(f)&isfinite(ss)&isfinite(hs)&isfinite(a);
            assert(nnz(valid)>=20, ...
                'Insufficient common cells for %s in %04d-%02d.', ...
                SYSTEMS{is},YEARS(iy),TOPAZ_MONTHS(im));

            SSS(iy,im,is) = sum(ss(valid).*a(valid))/sum(a(valid));
            FWV01(iy,im,is) = sum(f(valid).*a(valid))/1000;
            HSI15(iy,im,is) = sum(hs(valid).*a(valid))/sum(a(valid));
        end
    end

    fprintf('  %-23s common cells=%d; common area=%.0f km2\n', ...
        SYSTEMS{is},COMMON_CELL_COUNT(is),COMMON_AREA_KM2(is));
end


%% 6. BUILD PAIR-LEVEL MONTHLY CONTRASTS FOR BOTH MATCHING THRESHOLDS
% D(p,m) = Later-Timing year minus Earlier-Timing year.
% R(p,m) = D(p,m) - D(p,May), for June-September.
PAIR5_DATA = makePairMonthlyTable_F56( ...
    PAIR5,YEARS,SSS,FWV01,HSI15,SYSTEMS,ALL_MONTHS,OUTCOMES);
PAIR10_DATA = makePairMonthlyTable_F56( ...
    PAIR10,YEARS,SSS,FWV01,HSI15,SYSTEMS,ALL_MONTHS,OUTCOMES);

assert(height(PAIR5_DATA)>0,'No complete 5%% Q-matched ocean pairs remain.');
assert(height(PAIR10_DATA)>0,'No complete 10%% Q-matched ocean pairs remain.');



DATA=struct();
DATA.REG=REG; DATA.YEARS=YEARS; DATA.SYSTEMS=SYSTEMS; DATA.SHORT=SHORT;
DATA.Q_MayAug=Q_MayAug;
DATA.TOPAZ_MONTHS=TOPAZ_MONTHS; DATA.TOPAZ_DIR=TOPAZ_DIR; DATA.SREF=SREF;
DATA.MOUTH_LON=MOUTH_LON; DATA.MOUTH_LAT=MOUTH_LAT; DATA.RIVER_FILE=RIVER_FILE;
DATA.PAIR5_DATA=PAIR5_DATA; DATA.PAIR10_DATA=PAIR10_DATA;
DATA.COMMON_AREA_KM2=COMMON_AREA_KM2;
end

function [vol,isComplete] = monthlyVolumeFromDaily_F56(dateDT,Qdaily,yr,mo)
    nRiver = size(Qdaily,2);
    vol = nan(1,nRiver);
    isComplete = false(1,nRiver);

    firstDay = datetime(yr,mo,1);
    nextMonth = firstDay+calmonths(1);
    expectedDates = (firstDay:caldays(1):nextMonth-caldays(1))';

    idx = year(dateDT)==yr & month(dateDT)==mo;
    if ~any(idx), return; end

    datesSubset = dateshift(dateDT(idx),'start','day');
    qSubset = Qdaily(idx,:);
    [datesSubset,ord] = sort(datesSubset);
    qSubset = qSubset(ord,:);

    if numel(datesSubset)~=numel(expectedDates) || ...
            numel(unique(datesSubset))~=numel(expectedDates) || ...
            ~isequal(datesSubset(:),expectedDates(:))
        return;
    end

    for ir = 1:nRiver
        q = qSubset(:,ir);
        if all(isfinite(q)) && all(q>=0)
            vol(ir) = sum(q)*86400/1e9;
            isComplete(ir) = true;
        end
    end
end

function P = buildMatchedPairs_F56(YEARS,Q,TcentDays,threshold,maxGap,SYSTEMS)
    rows = cell(0,13);

    for is = 1:numel(SYSTEMS)
        for ia = 1:numel(YEARS)-1
            for ib = ia+1:numel(YEARS)
                if YEARS(ib)-YEARS(ia)>maxGap, continue; end

                vals = [Q(ia,is),Q(ib,is),TcentDays(ia,is),TcentDays(ib,is)];
                if any(~isfinite(vals)), continue; end
                if abs(TcentDays(ia,is)-TcentDays(ib,is))<1e-8, continue; end

                relQ = abs(Q(ib,is)-Q(ia,is))/mean([Q(ia,is),Q(ib,is)]);
                if relQ>threshold, continue; end

                if TcentDays(ia,is)<TcentDays(ib,is)
                    iEarly = ia;
                    iLate = ib;
                else
                    iEarly = ib;
                    iLate = ia;
                end

                rows(end+1,:) = {is,SYSTEMS{is},YEARS(iEarly),YEARS(iLate), ...
                    abs(YEARS(iLate)-YEARS(iEarly)),Q(iEarly,is),Q(iLate,is), ...
                    relQ,TcentDays(iEarly,is),TcentDays(iLate,is), ...
                    TcentDays(iLate,is)-TcentDays(iEarly,is), ...
                    YEARS(iLate)-YEARS(iEarly), ...
                    mean([Q(iEarly,is),Q(iLate,is)])}; %#ok<AGROW>
            end
        end
    end

    P = cell2table(rows,'VariableNames', ...
        {'SystemIndex','System','YearEarlierTiming','YearLaterTiming', ...
         'YearGapAbs','QEarlier_km3','QLater_km3','RelQDiff', ...
         'TimingEarlier_days','TimingLater_days','DeltaTiming_days', ...
         'DeltaCalendarYear','QPairMean_km3'});
    P.System = string(P.System);
    P.QMismatch_percent = P.RelQDiff*100;
end

function fn = locateTOPAZ_F56(folder,yr,mo)
    pat = sprintf('*_%04d%02d15_*.nc',yr,mo);
    ff = dir(fullfile(folder,sprintf('%04d',yr),pat));
    assert(numel(ff)==1, ...
        'Missing/duplicate TOPAZ file for %04d-%02d in %s', ...
        yr,mo,fullfile(folder,sprintf('%04d',yr)));
    fn = fullfile(ff(1).folder,ff(1).name);

    try
        tt = double(ncread(fn,'time'));
        if ~isempty(tt) && isfinite(tt(1))
            dt = datetime(1950,1,1)+hours(tt(1));
            assert(year(dt)==yr && month(dt)==mo, ...
                'TOPAZ time coordinate mismatch: %s',fn);
        end
    catch ME
        if contains(ME.message,'time coordinate mismatch')
            rethrow(ME);
        end
    end
end

function A = readTOPAZcube_F56(fn,varName,ix,iy,nz)
    A = double(ncread(fn,varName,[ix(1) iy(1) 1 1], ...
        [numel(ix) numel(iy) nz 1]));
    A = reshape(A,numel(ix),numel(iy),nz);
    A(~isfinite(A)|abs(A)>1e10) = NaN;
end

function d = greatCircleKm_F56(lon,lat,lon0,lat0)
    dl = mod(lon-lon0+180,360)-180;
    hav = sind((lat-lat0)/2).^2 + ...
        cosd(lat).*cosd(lat0).*sind(dl/2).^2;
    d = 2*6371*asin(sqrt(max(0,min(1,hav))));
end

function FWC = calcFWCSlabLinearBottom_F56(S,Z,H,wet,zlo,zhi,Sref)
% Integrate FWC = integral(1-S/Sref) dz over [zlo,zhi], truncated at H.
% Piecewise-linear salinity interpolation and linear bottom-tail
% extrapolation follow the established Figure 4.4.1/4.4.2 implementation.
    [nx,ny,~] = size(S);
    FWC = zeros(nx,ny);
    valid = isfinite(S)&S>=0&S<=45;
    bad = false(nx,ny);

    for iz = 1:numel(Z)-1
        z1 = Z(iz);
        z2 = Z(iz+1);
        dz = z2-z1;
        lo = max(z1,zlo);
        hi = min(z2,zhi);

        if hi>lo
            full = wet&H>=z2-1e-8;
            va = valid(:,:,iz);
            vb = valid(:,:,iz+1);
            bad = bad|(full&~(va&vb));
            ok = full&va&vb;

            if any(ok(:))
                a = S(:,:,iz);
                b = S(:,:,iz+1);
                salLo = a+(b-a)*((lo-z1)/dz);
                salHi = a+(b-a)*((hi-z1)/dz);
                FWC(ok) = FWC(ok)+(1-(salLo(ok)+salHi(ok))/(2*Sref))*(hi-lo);
            end
        end

        if iz>=2
            lower = max(zlo,z1);
            upper = min(zhi,H);
            tail = wet&H>z1+1e-8&H<z2-1e-8&upper>lower;
            have = valid(:,:,iz-1)&valid(:,:,iz);
            bad = bad|(tail&~have);
            ok = tail&have;

            if any(ok(:))
                prev = S(:,:,iz-1);
                top = S(:,:,iz);
                grad = (top-prev)/(z1-Z(iz-1));
                salLo = top+grad*(lower-z1);
                salHi = top+grad.*(upper-z1);
                physical = isfinite(salLo)&isfinite(salHi)& ...
                    salLo>=0&salLo<=45&salHi>=0&salHi<=45;
                bad = bad|(tail&have&~physical);
                ok = ok&physical;
                FWC(ok) = FWC(ok)+(1-(salLo(ok)+salHi(ok))/(2*Sref)).* ...
                    (upper(ok)-lower); % lower is scalar, upper varies by cell
            end
        end
    end

    FWC(~wet) = NaN;
    FWC(wet&H>zlo&bad) = NaN;
    FWC(wet&H<=zlo) = 0;
end

function HSI = calcHSI15_F56(S,Z,H,wet,g,beta0,maxDepth)
% HSI = g*beta0*[S(H*)-S(0)]/H*, H*=min(local depth,maxDepth).
% Salinity at H* is linearly interpolated or extrapolated to the local bottom.
    [nx,ny,nz] = size(S);
    assert(numel(Z)==nz,'HSI depth vector does not match salinity cube.');
    HSI = nan(nx,ny);

    Sflat = reshape(S,[],nz);
    Hflat = H(:);
    wetFlat = wet(:);
    Zrow = reshape(Z,1,[]);

    for ic = 1:numel(Hflat)
        if ~wetFlat(ic)||~isfinite(Hflat(ic))||Hflat(ic)<=0
            continue;
        end

        hstar = min(Hflat(ic),maxDepth);
        if ~isfinite(hstar)||hstar<=0, continue; end

        prof = Sflat(ic,:);
        if ~isfinite(prof(1))||prof(1)<0||prof(1)>45, continue; end

        valid = isfinite(prof)&prof>=0&prof<=45&Zrow<=Hflat(ic)+1e-6;
        zv = Zrow(valid);
        sv = prof(valid);
        if numel(zv)<2, continue; end

        exact = find(abs(zv-hstar)<1e-6,1);
        if ~isempty(exact)
            sH = sv(exact);
        else
            kShallow = find(zv<hstar,1,'last');
            kDeep = find(zv>hstar,1,'first');

            if ~isempty(kShallow)&&~isempty(kDeep)
                sH = interp1(zv([kShallow kDeep]), ...
                    sv([kShallow kDeep]),hstar,'linear');
            elseif isempty(kDeep)&&numel(zv)>=2
                sH = interp1(zv(end-1:end),sv(end-1:end), ...
                    hstar,'linear','extrap');
            else
                continue;
            end
        end

        if ~isfinite(sH)||sH<0||sH>45, continue; end
        HSI(ic) = g*beta0*(sH-prof(1))/hstar;
    end

    HSI = reshape(HSI,nx,ny);
end

function T = makePairMonthlyTable_F56(P,YEARS,SSS,FWV01,HSI15,SYSTEMS,ALL_MONTHS,OUTCOMES)
% Store both raw monthly pair differences D and May-referenced divergence R.
    varNames = {'SystemIndex','System','YearEarlierTiming','YearLaterTiming', ...
        'DeltaTiming_days','QMismatch_percent'};

    for iv = 1:numel(OUTCOMES)
        for im = 1:numel(ALL_MONTHS)
            varNames{end+1} = sprintf('D_%s_%s',OUTCOMES{iv},ALL_MONTHS{im}); %#ok<AGROW>
        end
        for im = 2:numel(ALL_MONTHS)
            varNames{end+1} = sprintf('R_%s_%s',OUTCOMES{iv},ALL_MONTHS{im}); %#ok<AGROW>
        end
    end

    rows = cell(0,numel(varNames));
    for ip = 1:height(P)
        is = P.SystemIndex(ip);
        iE = find(YEARS==P.YearEarlierTiming(ip),1);
        iL = find(YEARS==P.YearLaterTiming(ip),1);
        if isempty(iE)||isempty(iL), continue; end

        Dall = nan(3,5);
        for im = 1:5
            idx = im+1; % April=1, May=2,...September=6
            Dall(1,im) = SSS(iL,idx,is)-SSS(iE,idx,is);
            Dall(2,im) = FWV01(iL,idx,is)-FWV01(iE,idx,is);
            Dall(3,im) = HSI15(iL,idx,is)-HSI15(iE,idx,is);
        end
        if any(~isfinite(Dall(:))), continue; end

        Rall = Dall(:,2:5)-Dall(:,1);
        row = {is,SYSTEMS{is},P.YearEarlierTiming(ip), ...
            P.YearLaterTiming(ip),P.DeltaTiming_days(ip), ...
            P.QMismatch_percent(ip)};
        for iv = 1:3
            row = [row,num2cell(Dall(iv,:)),num2cell(Rall(iv,:))]; %#ok<AGROW>
        end
        rows(end+1,:) = row; %#ok<AGROW>
    end

    T = cell2table(rows,'VariableNames',varNames);
    T.System = string(T.System);
end

function testBudgetSlabs()
    Z = [0; 5; 10; 15; 25; 35];
    H = [5 8 14; 18 27 30; 32 35 40];
    wet = true(size(H));
    S = repmat(reshape(30+0.1*Z,1,1,[]),3,3,1);
    for k=1:numel(Z)
        layer=S(:,:,k); layer(H<Z(k))=NaN; S(:,:,k)=layer;
    end
    for bounds=[0 10;10 20;10 30]'
        lo=bounds(1); hi=bounds(2);
        F=calcFWCSlabLinearBottom_F56(S,Z,H,wet,lo,hi,34.8);
        top=max(lo,min(H,hi));
        exact=(top-lo).*(1-(30+0.05*(top+lo))/34.8);
        assert(all(abs(F(:)-exact(:))<1e-10),'FWC slab regression test failed.');
    end
    fprintf('FWC integration test passed (0-10 and 10-30 m).\n');
end

function C = budgetConvergence(D)
% Upper-10 m freshwater-equivalent horizontal convergence (mm/month).
% CONV, TX and TY are arranged by x, y, year and month on each cropped grid.
% The fixed interior mask requires complete coverage for all 84 months.
YEARS = D.YEARS(:);
NY = numel(YEARS);
MONTHS = 4:9;
NMONTH = numel(MONTHS);
REG = D.REG;
SHORT = D.SHORT;
TOPAZ_DIR = D.TOPAZ_DIR;
SREF = D.SREF;

fprintf('\n============================================================\n');
fprintf('SECTION 4.4 SHARED RAW TOPAZ CONVERGENCE CORE\n');
fprintf('Original TOPAZ4B so/vxo/vyo | %d-%d | April-September\n', ...
    YEARS(1),YEARS(end));
fprintf('Upper layer: 0-10 m | four established shelf domains\n');
fprintf('============================================================\n');

%% 1. READ ORIGINAL GRID
gridFile = locateTOPAZRawConv44(TOPAZ_DIR,YEARS(1),5);

lonAll = double(ncread(gridFile,'longitude'));
latAll = double(ncread(gridFile,'latitude'));
xAll = double(ncread(gridFile,'x')); xAll=xAll(:);
yAll = double(ncread(gridFile,'y')); yAll=yAll(:);
zAll = double(ncread(gridFile,'depth')); zAll=zAll(:);

[nxAll,nyAll] = size(lonAll);
assert(isequal(size(latAll),[nxAll nyAll]), ...
    'TOPAZ longitude/latitude dimensions do not match.');
assert(numel(xAll)==nxAll && numel(yAll)==nyAll, ...
    'TOPAZ projected x/y coordinates do not match the grid.');
assert(abs(zAll(1))<1e-8 && all(diff(zAll)>0), ...
    'Unexpected TOPAZ vertical depth coordinate.');

% Exact conversion already used in Section 4.3 raw-data processing.
dx_km = abs(median(diff(xAll),'omitnan'))*100;
dy_km = abs(median(diff(yAll),'omitnan'))*100;
xMetres = xAll*1e5;
yMetres = yAll*1e5;

assert(abs(dx_km-12.5)<1 && abs(dy_km-12.5)<1, ...
    'TOPAZ grid spacing is not approximately 12.5 km under Section 4.3 convention.');

iz10 = find(zAll>=10,1,'first');
assert(~isempty(iz10),'TOPAZ depth coordinate does not reach 10 m.');
Z = zAll(1:iz10);
assert(Z(end)>=10,'TOPAZ vertical levels do not bracket 10 m.');

fprintf('TOPAZ grid: %d x %d | dx=%.2f km | dy=%.2f km\n', ...
    nxAll,nyAll,dx_km,dy_km);
fprintf('0-10 m integration uses %d levels; exact 10-m interpolation is applied.\n',numel(Z));

%% 2. BUILD THE SAME SECTION 4.3 COMMON-CELL AND INTERIOR MASKS
BASE_MASK = cell(4,1);
INTERIOR_MASK = cell(4,1);
METRIC_H = cell(4,1);
AREA_KM2 = cell(4,1);
LON_LOCAL = cell(4,1);
LAT_LOCAL = cell(4,1);
BATHY = cell(4,1);
MAP_LIMITS = cell(4,1);
CONV = cell(4,1);

for is = 1:4
    R = REG(is);
    nx = numel(R.ix);
    ny = numel(R.iy);

    commonGrid = false(nx,ny);
    commonGrid(R.ids(R.common)) = true;

    % Require a complete upper-10 m water column and the fixed Section 4.3
    % common salinity/FWC/HSI cells.
    base = commonGrid & isfinite(R.H) & R.H>=10-1e-6 & R.wet;

    % Central differences require the centre and all four cardinal neighbours.
    interior = false(nx,ny);
    interior(2:end-1,2:end-1) = ...
        base(2:end-1,2:end-1) & ...
        base(1:end-2,2:end-1) & base(3:end,2:end-1) & ...
        base(2:end-1,1:end-2) & base(2:end-1,3:end);

    assert(nnz(interior)>=20, ...
        '%s has fewer than 20 interior cells for the convergence calculation.',SHORT{is});

    BASE_MASK{is} = base;
    INTERIOR_MASK{is} = interior;
    METRIC_H{is} = (1+sind(R.lat))/2;
    AREA_KM2{is} = double(R.area);

    mouthLon = D.MOUTH_LON{is};
    centreLon = atan2d(mean(sind(mouthLon)),mean(cosd(mouthLon)));
    LON_LOCAL{is} = centreLon + mod(R.lon-centreLon+180,360)-180;
    LAT_LOCAL{is} = R.lat;

    BATHY{is} = readTOPAZBathymetryRawConv44(gridFile,R.ix,R.iy);

    xx = LON_LOCAL{is}(interior);
    yy = LAT_LOCAL{is}(interior);
    MAP_LIMITS{is} = [min(xx)-1.0 max(xx)+1.0 min(yy)-0.7 max(yy)+0.7];

    CONV{is} = nan(nx,ny,NY,NMONTH,'single');
    TX{is}=CONV{is}; TY{is}=CONV{is};

    fprintf('%-10s common 0-10 m cells=%d | interior cells=%d\n', ...
        SHORT{is},nnz(base),nnz(interior));
end

%% 3. CALCULATE ORIGINAL TOPAZ MONTHLY UPPER-10 m CONVERGENCE
fprintf('\nCalculating monthly upper-10 m freshwater convergence from raw TOPAZ...\n');

for iy = 1:NY
    yr = YEARS(iy);

    for im = 1:NMONTH
        mo = MONTHS(im);
        ncFile = locateTOPAZRawConv44(TOPAZ_DIR,yr,mo);
        secondsMonth = eomday(yr,mo)*86400;

        for is = 1:4
            R = REG(is);

            S = readTOPAZCubeRawConv44(ncFile,'so',R.ix,R.iy,iz10);
            U = readTOPAZCubeRawConv44(ncFile,'vxo',R.ix,R.iy,iz10);
            V = readTOPAZCubeRawConv44(ncFile,'vyo',R.ix,R.iy,iz10);

            S(S<0|S>45) = NaN;

            [Fx,Fy,validFlux] = integrateFreshwater10mRawConv44( ...
                U,V,S,Z,BASE_MASK{is},SREF);

            [conv,validDiv] = calculateConvergenceRawConv44( ...
                Fx,Fy,METRIC_H{is},xMetres(R.ix),yMetres(R.iy), ...
                INTERIOR_MASK{is},secondsMonth);

            conv(~validDiv) = NaN;
            CONV{is}(:,:,iy,im) = single(conv);
            TX{is}(:,:,iy,im)=single(Fx*secondsMonth);
            TY{is}(:,:,iy,im)=single(Fy*secondsMonth);

            if iy==1 && im==1
                fprintf('  %-10s first month: valid flux=%d; valid convergence=%d\n', ...
                    SHORT{is},nnz(validFlux),nnz(validDiv));
            end
        end
    end

    fprintf('  TOPAZ %04d complete (%d/%d years)\n',yr,iy,NY);
end

%% 4. ONE FIXED MASK ACROSS ALL 84 MONTHLY FIELDS
TRANSPORT_MASK = cell(4,1);
N_TRANSPORT_CELLS = zeros(4,1);
TRANSPORT_AREA_COVERAGE = nan(4,1);

for is = 1:4
    A = CONV{is};
    nx = size(A,1);
    ny = size(A,2);

    allValid = all(reshape(isfinite(A),nx*ny,NY*NMONTH),2);
    fixed = reshape(allValid,nx,ny) & INTERIOR_MASK{is};

    TRANSPORT_MASK{is} = fixed;
    N_TRANSPORT_CELLS(is) = nnz(fixed);

    baseArea = sum(AREA_KM2{is}(INTERIOR_MASK{is}),'omitnan');
    fixedArea = sum(AREA_KM2{is}(fixed),'omitnan');
    TRANSPORT_AREA_COVERAGE(is) = fixedArea/baseArea;

    assert(N_TRANSPORT_CELLS(is)>=20, ...
        '%s has fewer than 20 fixed transport cells.',SHORT{is});
    assert(TRANSPORT_AREA_COVERAGE(is)>=0.30, ...
        '%s retains less than 30%% of its interior area.',SHORT{is});

    fprintf('%-10s fixed cells=%d | retained interior area=%.1f%%\n', ...
        SHORT{is},N_TRANSPORT_CELLS(is),100*TRANSPORT_AREA_COVERAGE(is));
end

%% 5. RETURN ALL RAW-DERIVED FIELDS
C = struct();
C.TOPAZ_DIR = TOPAZ_DIR;
C.YEARS = YEARS;
C.MONTHS = MONTHS;
C.dx_km = dx_km;
C.dy_km = dy_km;
C.Z = Z;
C.CONV = CONV; C.TX=TX; C.TY=TY;
C.sx=sign(xAll(2)-xAll(1)); C.sy=sign(yAll(2)-yAll(1));
C.BASE_MASK = BASE_MASK;
C.INTERIOR_MASK = INTERIOR_MASK;
C.TRANSPORT_MASK = TRANSPORT_MASK;
C.METRIC_H = METRIC_H;
C.AREA_KM2 = AREA_KM2;
C.LON_LOCAL = LON_LOCAL;
C.LAT_LOCAL = LAT_LOCAL;
C.BATHY = BATHY;
C.MAP_LIMITS = MAP_LIMITS;
C.N_TRANSPORT_CELLS = N_TRANSPORT_CELLS;
C.TRANSPORT_AREA_COVERAGE = TRANSPORT_AREA_COVERAGE;

fprintf('\nRaw upper-10 m convergence calculation complete.\n');
end

%% LOCAL FUNCTIONS
function fn = locateTOPAZRawConv44(folder,yr,mo)
    pat = sprintf('*_%04d%02d15_*.nc',yr,mo);
    ff = dir(fullfile(folder,sprintf('%04d',yr),pat));
    assert(numel(ff)==1, ...
        'Missing/duplicate TOPAZ file for %04d-%02d in %s', ...
        yr,mo,fullfile(folder,sprintf('%04d',yr)));
    fn = fullfile(ff(1).folder,ff(1).name);

    try
        tt = double(ncread(fn,'time'));
        if ~isempty(tt) && isfinite(tt(1))
            dt = datetime(1950,1,1)+hours(tt(1));
            assert(year(dt)==yr && month(dt)==mo, ...
                'TOPAZ time coordinate mismatch: %s',fn);
        end
    catch ME
        if contains(ME.message,'time coordinate mismatch')
            rethrow(ME);
        end
    end
end

function A = readTOPAZCubeRawConv44(fn,varName,ix,iy,nz)
    info = ncinfo(fn,varName);
    dims = lower(string({info.Dimensions.Name}));
    assert(isequal(dims,["x","y","depth","time"]), ...
        'Unexpected dimensions for %s: %s',varName,strjoin(dims,','));

    A = double(ncread(fn,varName,[ix(1),iy(1),1,1], ...
        [numel(ix),numel(iy),nz,1]));
    A = reshape(A,numel(ix),numel(iy),nz);
    A(~isfinite(A)|abs(A)>1e6) = NaN;

    try
        fv = double(ncreadatt(fn,varName,'_FillValue'));
        A(A==fv) = NaN;
    catch
    end
    try
        mv = double(ncreadatt(fn,varName,'missing_value'));
        A(A==mv) = NaN;
    catch
    end
end

function H = readTOPAZBathymetryRawConv44(fn,ix,iy)
    H = double(ncread(fn,'model_depth',[ix(1),iy(1)], ...
        [numel(ix),numel(iy)]));
    H(~isfinite(H)|abs(H)>1e6|H<=0) = NaN;
end

function [Fx,Fy,valid] = integrateFreshwater10mRawConv44(U,V,S,Z,baseMask,Sref)
    [nx,ny,nz] = size(S);
    assert(isequal(size(U),size(S))&&isequal(size(V),size(S)), ...
        'TOPAZ so/vxo/vyo dimensions are inconsistent.');
    assert(numel(Z)==nz,'Depth vector does not match TOPAZ cubes.');

    Fx = zeros(nx,ny);
    Fy = zeros(nx,ny);
    valid = baseMask;

    for k = 1:nz-1
        z1 = Z(k);
        z2 = Z(k+1);
        if z1>=10, break; end

        zHi = min(z2,10);
        dz = zHi-z1;
        if dz<=0, continue; end
        alpha = dz/(z2-z1);

        s1=S(:,:,k); s2=S(:,:,k+1);
        u1=U(:,:,k); u2=U(:,:,k+1);
        v1=V(:,:,k); v2=V(:,:,k+1);

        qx1=u1.*(1-s1/Sref);
        qx2=u2.*(1-s2/Sref);
        qy1=v1.*(1-s1/Sref);
        qy2=v2.*(1-s2/Sref);

        valid = valid & isfinite(qx1)&isfinite(qx2)& ...
            isfinite(qy1)&isfinite(qy2);

        qxHi = qx1+alpha*(qx2-qx1);
        qyHi = qy1+alpha*(qy2-qy1);

        Fx = Fx+0.5*(qx1+qxHi)*dz;
        Fy = Fy+0.5*(qy1+qyHi)*dz;
    end

    Fx(~valid)=NaN;
    Fy(~valid)=NaN;
end

function [conv,valid] = calculateConvergenceRawConv44( ...
    Fx,Fy,h,xMetres,yMetres,interiorMask,secondsMonth)

    [nx,ny] = size(Fx);
    conv = nan(nx,ny);
    valid = false(nx,ny);

    hFx = h.*Fx;
    hFy = h.*Fy;

    dx2 = reshape(xMetres(3:end)-xMetres(1:end-2),[],1);
    dy2 = reshape(yMetres(3:end)-yMetres(1:end-2),1,[]);

    dX = (hFx(3:end,2:end-1)-hFx(1:end-2,2:end-1))./dx2;
    dY = (hFy(2:end-1,3:end)-hFy(2:end-1,1:end-2))./dy2;

    hC = h(2:end-1,2:end-1);
    good = interiorMask(2:end-1,2:end-1) & ...
        isfinite(dX)&isfinite(dY)&isfinite(hC)&hC>0;

    div = (dX+dY)./(hC.^2);
    convInner = -div*secondsMonth*1000; % mm per calendar month

    tmp = nan(nx,ny);
    tmp(2:end-1,2:end-1) = convInner;
    validTmp = false(nx,ny);
    validTmp(2:end-1,2:end-1) = good;

    conv(validTmp) = tmp(validTmp);
    valid = validTmp;
end
