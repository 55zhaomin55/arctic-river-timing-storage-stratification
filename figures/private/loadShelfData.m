function DATA = loadShelfData()
% Shared analysis for Figures 5–9. Cache only within one managed run.
cfg = openresearch_config();
persistent lastData lastRun
runID = getenv('ARCTIC_RUN_ID');
if ~isempty(runID) && isequal(runID,lastRun)
    DATA = lastData;
    return
end
initialRng = rng;
restoreRng = onCleanup(@() rng(initialRng));
input = fullfile(cfg.processedRoot,'ShelfMonthly.mat');
RIVER_FILE = cfg.dailyDischargeMat;
TOPAZ_DIR = cfg.topazDir;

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

NBOOT = 4999;
RNG_SEED = 20261203;
rng(RNG_SEED,'twister');

MONTH_NAMES = {'June','July','August','September'};
MONTH_SHORT = {'Jun','Jul','Aug','Sep'};
OUTCOMES = {'SSS','FWV01','HSI15'};
ALL_MONTHS = {'May','June','July','August','September'};


if cfg.rebuild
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

    %% READ TOPAZ GRID AND BUILD THE FOUR FIXED SHELF DOMAINS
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

    izHSI = find(zAll>=HSI_DEPTH,1,'first');
    assert(~isempty(izHSI),'TOPAZ depth levels do not reach 15 m.');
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
                sss = salFlat(ids,1);
                sss(~isfinite(sss) | sss<0 | sss>45) = NaN;

                REG(is).SSS0(:,t) = single(sss);
                REG(is).FWC01(:,t) = single(f01(ids));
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



    % Keep FWC for Figure 9 and grid geometry for the controls in Figure 12.
    REG = rmfield(REG,{'SSS0','HSI15','H','wet'});
    % Combine the two Kara tributaries before saving. Omit unused rivers.
    Qsystem = nan(NY,4,4);
    for is = 1:4
        rivers = RIVER_GROUPS{is};
        q = sum(Qmonthly(:,:,rivers),3);
        q(~all(Qcomplete(:,:,rivers),3)) = NaN;
        Qsystem(:,:,is) = q;
    end
    save(input,'YEARS','TOPAZ_MONTHS','SYSTEMS','Qsystem','REG','SSS','FWV01', ...
        'HSI15','COMMON_CELL_COUNT','COMMON_AREA_KM2','-v7');
else
    I = load(input);
    assert(isequal(I.YEARS,YEARS) && isequal(I.TOPAZ_MONTHS,TOPAZ_MONTHS) && ...
        isequal(I.SYSTEMS,SYSTEMS),'Shelf input year, month or system order mismatch.');
    Qsystem = I.Qsystem;
    REG = I.REG;
    SSS = I.SSS;
    FWV01 = I.FWV01;
    HSI15 = I.HSI15;
    COMMON_CELL_COUNT = I.COMMON_CELL_COUNT;
    COMMON_AREA_KM2 = I.COMMON_AREA_KM2;
end

%% Derive timing and volume from system monthly runoff
Q_MayAug = nan(NY,4);
TimingCentroidMonth = nan(NY,4);
TimingCentroidDays = nan(NY,4);

for is = 1:4
    for iy = 1:NY
        q4 = Qsystem(iy,:,is);


        if any(~isfinite(q4)) || ...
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

fprintf('\nVALID YEARS\n');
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

%% 6. BUILD PAIR-LEVEL MONTHLY CONTRASTS FOR BOTH MATCHING THRESHOLDS
% D(p,m) = Later-Timing year minus Earlier-Timing year.
% R(p,m) = D(p,m) - D(p,May), for June-September.
PAIR5_DATA = makePairMonthlyTable_F56( ...
    PAIR5,YEARS,SSS,FWV01,HSI15,SYSTEMS,ALL_MONTHS,OUTCOMES);
PAIR10_DATA = makePairMonthlyTable_F56( ...
    PAIR10,YEARS,SSS,FWV01,HSI15,SYSTEMS,ALL_MONTHS,OUTCOMES);

assert(height(PAIR5_DATA)>0,'No complete 5%% Q-matched ocean pairs remain.');
assert(height(PAIR10_DATA)>0,'No complete 10%% Q-matched ocean pairs remain.');


%% 7. YEAR-NODE BOOTSTRAP COUNTS
% The same calendar-year node draws are shared by all figures and outcomes.
BOOT_COUNTS = zeros(NBOOT,NY);
for b = 1:NBOOT
    draw = randi(NY,NY,1);
    BOOT_COUNTS(b,:) = accumarray(draw,1,[NY 1])';
end


%% 8. DERIVE ALL FIGURE DATA
SUMMARY_RAW = summarizeRawMonthlyDifferences_F56( ...
    PAIR5_DATA,YEARS,SYSTEMS,ALL_MONTHS,OUTCOMES,BOOT_COUNTS);

[SUMMARY_TIMING,BOOT_TIMING,PROFILE_TIMING] = ...
    estimateTimingSensitivity_F56( ...
    PAIR5_DATA,PAIR10_DATA,YEARS,TimingCentroidDays,SYSTEMS, ...
    MONTH_NAMES,OUTCOMES,BOOT_COUNTS);

SPATIAL = buildSpatialSeasonalComposites_F56( ...
    REG,PAIR5,YEARS,SYSTEMS,TOPAZ_MONTHS);


spatialRows = cell(0,6);
for is = 1:4
    for im = 1:4
        for ic = 1:numel(SPATIAL(is).Lon)
            v = SPATIAL(is).MeanFWC_mm(ic,im);
            if ~isfinite(v), continue; end
            spatialRows(end+1,:) = {SYSTEMS{is},SPATIAL(is).Month{im}, ...
                SPATIAL(is).Lon(ic),SPATIAL(is).Lat(ic),v,SPATIAL(is).Npairs}; %#ok<AGROW>
        end
    end
end
SPATIAL_TABLE = cell2table(spatialRows,'VariableNames', ...
    {'System','Month','Longitude','Latitude', ...
     'MeanMayReferencedFWC01_mm','Npairs'});
SPATIAL_TABLE.System = string(SPATIAL_TABLE.System);
SPATIAL_TABLE.Month = string(SPATIAL_TABLE.Month);

qcRows = cell(4,10);
for is = 1:4
    P5 = PAIR5_DATA(PAIR5_DATA.SystemIndex==is,:);
    P10 = PAIR10_DATA(PAIR10_DATA.SystemIndex==is,:);
    i5 = SUMMARY_TIMING.TimingIQR_days_reference5( ...
        SUMMARY_TIMING.SystemIndex==is);
    qcRows(is,:) = {SYSTEMS{is},height(P5),height(P10), ...
        numel(unique([P5.YearEarlierTiming;P5.YearLaterTiming])), ...
        mean(P5.DeltaTiming_days),mean(P5.QMismatch_percent), ...
        COMMON_CELL_COUNT(is),COMMON_AREA_KM2(is),i5(1), ...
        mean(P10.QMismatch_percent)};
end
QC_TABLE = cell2table(qcRows,'VariableNames', ...
    {'System','Npairs5_complete','Npairs10_complete','NUniqueYears5', ...
     'MeanTimingGap5_days','MeanQMismatch5_percent','CommonCellCount', ...
     'CommonArea_km2','TimingIQR_reference5_days','MeanQMismatch10_percent'});
QC_TABLE.System = string(QC_TABLE.System);

% Return all raw-derived data needed by the figure scripts.
DATA = struct();
DATA.REG = REG;
DATA.QMONTH = Qsystem;
DATA.YEARS = YEARS;
DATA.TOPAZ_MONTHS = TOPAZ_MONTHS;
DATA.SYSTEMS = SYSTEMS;
DATA.SHORT = SHORT;
DATA.MOUTH_LON = MOUTH_LON;
DATA.MOUTH_LAT = MOUTH_LAT;
DATA.ALL_MONTHS = ALL_MONTHS;
DATA.MONTH_NAMES = MONTH_NAMES;
DATA.OUTCOMES = OUTCOMES;
DATA.Q_MayAug = Q_MayAug;
DATA.TimingCentroidMonth = TimingCentroidMonth;
DATA.TimingCentroidDays = TimingCentroidDays;
DATA.PAIR5 = PAIR5;
DATA.PAIR10 = PAIR10;
DATA.PAIR5_DATA = PAIR5_DATA;
DATA.PAIR10_DATA = PAIR10_DATA;
DATA.SSS = SSS;
DATA.FWV01 = FWV01;
DATA.HSI15 = HSI15;
DATA.SUMMARY_RAW = SUMMARY_RAW;
DATA.SUMMARY_TIMING = SUMMARY_TIMING;
DATA.BOOT_TIMING = BOOT_TIMING;
DATA.PROFILE_TIMING = PROFILE_TIMING;
DATA.SPATIAL = SPATIAL;
DATA.SPATIAL_TABLE = SPATIAL_TABLE;
DATA.QC_TABLE = QC_TABLE;
DATA.COMMON_CELL_COUNT = COMMON_CELL_COUNT;
DATA.COMMON_AREA_KM2 = COMMON_AREA_KM2;
DATA.SREF = SREF;
DATA.BETA0 = BETA0;
DATA.HSI_DEPTH = HSI_DEPTH;
DATA.RADIUS_KM = RADIUS_KM;
DATA.BATH_MIN = BATH_MIN;
DATA.BATH_MAX = BATH_MAX;
DATA.Q_MATCH = Q_MATCH;
DATA.Q_MATCH_SENS = Q_MATCH_SENS;
DATA.MAX_YEAR_GAP = MAX_YEAR_GAP;
DATA.NBOOT = NBOOT;
DATA.RNG_SEED = RNG_SEED;


tables = {'PAIR5_DATA','PAIR10_DATA','SUMMARY_RAW','SUMMARY_TIMING', ...
    'PROFILE_TIMING','SPATIAL_TABLE','QC_TABLE'};
for k = 1:numel(tables)
    writetable(DATA.(tables{k}),fullfile(cfg.outputRoot,['Shelf_' tables{k} '.csv']));
end
if ~isempty(runID)
    lastRun = runID;
    lastData = DATA;
end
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
                    (upper(ok)-lower);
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

function SUMMARY = summarizeRawMonthlyDifferences_F56( ...
    T,YEARS,SYSTEMS,ALL_MONTHS,OUTCOMES,BOOT_COUNTS)
% Year-node bootstrap of the mean raw later-minus-earlier pair contrast.
    NBOOT = size(BOOT_COUNTS,1);
    rows = cell(0,12);

    for is = 1:numel(SYSTEMS)
        Ts = T(T.SystemIndex==is,:);
        nPair = height(Ts);
        assert(nPair>=3,'Too few complete 5%% pairs for %s.',SYSTEMS{is});

        ia = zeros(nPair,1);
        ib = zeros(nPair,1);
        for ip = 1:nPair
            ia(ip) = find(YEARS==Ts.YearEarlierTiming(ip),1);
            ib(ip) = find(YEARS==Ts.YearLaterTiming(ip),1);
        end

        for iv = 1:numel(OUTCOMES)
            for im = 1:numel(ALL_MONTHS)
                vn = sprintf('D_%s_%s',OUTCOMES{iv},ALL_MONTHS{im});
                y = double(Ts.(vn));
                est = mean(y,'omitnan');

                bootMean = nan(NBOOT,1);
                for b = 1:NBOOT
                    counts = double(BOOT_COUNTS(b,:)');
                    w = counts(ia).*counts(ib);
                    good = isfinite(y)&isfinite(w)&w>0;
                    if any(good)
                        bootMean(b) = sum(w(good).*y(good))/sum(w(good));
                    end
                end

                validBoot = bootMean(isfinite(bootMean));
                if numel(validBoot)>=100
                    lo = localPercentile_F56(validBoot,2.5);
                    hi = localPercentile_F56(validBoot,97.5);
                    if est>0
                        support = mean(validBoot>0);
                    elseif est<0
                        support = mean(validBoot<0);
                    else
                        support = NaN;
                    end
                else
                    lo = NaN; hi = NaN; support = NaN;
                end

                rows(end+1,:) = {is,SYSTEMS{is},OUTCOMES{iv}, ...
                    ALL_MONTHS{im},im,nPair,est,lo,hi,support, ...
                    mean(Ts.DeltaTiming_days),mean(Ts.QMismatch_percent)}; %#ok<AGROW>
            end
        end
    end

    SUMMARY = cell2table(rows,'VariableNames', ...
        {'SystemIndex','System','Outcome','Month','MonthIndex','Npairs', ...
         'MeanLaterMinusEarlier','CI95Low','CI95High', ...
         'BootstrapDirectionSupport','MeanTimingGap_days','MeanQMismatch_percent'});
    SUMMARY.System = string(SUMMARY.System);
    SUMMARY.Outcome = string(SUMMARY.Outcome);
    SUMMARY.Month = string(SUMMARY.Month);
end

function [SUMMARY,BOOT_EFFECT,PROFILE] = estimateTimingSensitivity_F56( ...
    PAIR5,PAIR10,YEARS,TIMING_DAYS,SYSTEMS,MONTHS,OUTCOMES,BOOT_COUNTS)
% Regress May-referenced pair divergence on the matched-pair Timing gap.
% Both 5% and 10% cohorts use the Timing IQR defined by the 5% cohort,
% ensuring directly comparable effect scales.
    NBOOT = size(BOOT_COUNTS,1);
    nYears = numel(YEARS);
    nMon = numel(MONTHS);
    nOut = numel(OUTCOMES);
    nSys = numel(SYSTEMS);
    thresholds = [5 10];

    BOOT_EFFECT = cell(2,1);
    for it = 1:2
        BOOT_EFFECT{it} = nan(NBOOT,nMon,nOut,nSys);
    end

    rows = cell(0,16);
    profileRows = cell(0,12);

    for is = 1:nSys
        T5 = PAIR5(PAIR5.SystemIndex==is,:);
        assert(height(T5)>=3,'Too few complete 5%% pairs for %s.',SYSTEMS{is});

        refYears = unique([T5.YearEarlierTiming;T5.YearLaterTiming]);
        refMask = ismember(YEARS,refYears)&isfinite(TIMING_DAYS(:,is));
        refTiming = TIMING_DAYS(refMask,is);
        timingIQRref = localPercentile_F56(refTiming,75)- ...
                       localPercentile_F56(refTiming,25);
        assert(isfinite(timingIQRref)&&timingIQRref>0, ...
            'Invalid 5%% reference Timing IQR for %s.',SYSTEMS{is});

        for it = 1:2
            if it==1
                T = T5;
            else
                T = PAIR10(PAIR10.SystemIndex==is,:);
            end
            nPair = height(T);
            assert(nPair>=3,'Too few complete %d%% pairs for %s.', ...
                thresholds(it),SYSTEMS{is});

            x = T.DeltaTiming_days/3;
            ia = zeros(nPair,1);
            ib = zeros(nPair,1);
            for ip = 1:nPair
                ia(ip) = find(YEARS==T.YearEarlierTiming(ip),1);
                ib(ip) = find(YEARS==T.YearLaterTiming(ip),1);
            end

            Y = nan(nPair,nMon,nOut);
            for iv = 1:nOut
                for im = 1:nMon
                    vn = sprintf('R_%s_%s',OUTCOMES{iv},MONTHS{im});
                    Y(:,im,iv) = double(T.(vn));
                end
            end

            pointSlope = nan(nMon,nOut);
            pointEffect = nan(nMon,nOut);
            for iv = 1:nOut
                for im = 1:nMon
                    pointSlope(im,iv) = weightedSlope_F56( ...
                        x,Y(:,im,iv),ones(nPair,1));
                    pointEffect(im,iv) = pointSlope(im,iv)*(timingIQRref/3);
                end
            end

            for b = 1:NBOOT
                counts = double(BOOT_COUNTS(b,:)');
                pairWeight = counts(ia).*counts(ib);

                % Bootstrap the common IQR from the primary 5% cohort years.
                tcSample = bootstrapTimingSample_F56( ...
                    TIMING_DAYS(:,is),refMask,counts);
                if numel(tcSample)>=4
                    bootIQR = localPercentile_F56(tcSample,75)- ...
                              localPercentile_F56(tcSample,25);
                else
                    bootIQR = NaN;
                end
                if ~isfinite(bootIQR)||bootIQR<=0, continue; end

                for iv = 1:nOut
                    for im = 1:nMon
                        bb = weightedSlope_F56(x,Y(:,im,iv),pairWeight);
                        BOOT_EFFECT{it}(b,im,iv,is) = bb*(bootIQR/3);
                    end
                end
            end

            for iv = 1:nOut
                for im = 1:nMon
                    boot = BOOT_EFFECT{it}(:,im,iv,is);
                    boot = boot(isfinite(boot));
                    if numel(boot)>=100
                        lo = localPercentile_F56(boot,2.5);
                        hi = localPercentile_F56(boot,97.5);
                    else
                        lo = NaN; hi = NaN;
                    end

                    est = pointEffect(im,iv);
                    if est>0 && ~isempty(boot)
                        support = mean(boot>0);
                    elseif est<0 && ~isempty(boot)
                        support = mean(boot<0);
                    else
                        support = NaN;
                    end

                    rows(end+1,:) = {thresholds(it),is,SYSTEMS{is}, ...
                        OUTCOMES{iv},MONTHS{im},im,nPair, ...
                        numel(refYears),timingIQRref,mean(T.DeltaTiming_days), ...
                        mean(T.QMismatch_percent),pointSlope(im,iv), ...
                        est,lo,hi,support}; %#ok<AGROW>
                end
            end

            % Descriptive onset, peak and September retention for this profile.
            for iv = 1:nOut
                eff = pointEffect(:,iv);
                absEff = abs(eff);
                absEff(~isfinite(absEff)) = -Inf;
                [peakMagnitude,peakIdx] = max(absEff);

                if ~isfinite(peakMagnitude)||peakMagnitude<eps
                    peakEff = NaN;
                    onsetIdx = NaN;
                    retention = NaN;
                    pMonth = 'Not resolved';
                    oMonth = 'Not resolved';
                else
                    peakEff = eff(peakIdx);
                    sameSign = sign(eff(1:peakIdx))==sign(peakEff);
                    half = abs(eff(1:peakIdx))>=0.5*abs(peakEff);
                    idx = find(sameSign&half&isfinite(eff(1:peakIdx)),1,'first');
                    if isempty(idx), onsetIdx=peakIdx; else, onsetIdx=idx; end
                    retention = 100*eff(end)/peakEff;
                    pMonth = MONTHS{peakIdx};
                    oMonth = MONTHS{onsetIdx};
                end

                profileRows(end+1,:) = {thresholds(it),is,SYSTEMS{is}, ...
                    OUTCOMES{iv},nPair,timingIQRref,pMonth,peakEff, ...
                    oMonth,retention,eff(1),eff(end)}; %#ok<AGROW>
            end

            fprintf('  Timing sensitivity: %s | %d%% match n=%d | reference IQR=%.2f d\n', ...
                SYSTEMS{is},thresholds(it),nPair,timingIQRref);
        end
    end

    SUMMARY = cell2table(rows,'VariableNames', ...
        {'QMatchPercent','SystemIndex','System','Outcome','Month','MonthIndex', ...
         'Npairs','NUniqueYears_reference5','TimingIQR_days_reference5', ...
         'MeanTimingGap_days','MeanQMismatch_percent','Slope_per3day', ...
         'Effect_perTimingIQR','CI95Low','CI95High','BootstrapDirectionSupport'});
    SUMMARY.System = string(SUMMARY.System);
    SUMMARY.Outcome = string(SUMMARY.Outcome);
    SUMMARY.Month = string(SUMMARY.Month);

    PROFILE = cell2table(profileRows,'VariableNames', ...
        {'QMatchPercent','SystemIndex','System','Outcome','Npairs', ...
         'TimingIQR_days_reference5','PeakMonth','PeakEffect_perTimingIQR', ...
         'HalfPeakOnsetMonth','SeptemberRetention_percent', ...
         'JuneEffect_perTimingIQR','SeptemberEffect_perTimingIQR'});
    PROFILE.System = string(PROFILE.System);
    PROFILE.Outcome = string(PROFILE.Outcome);
    PROFILE.PeakMonth = string(PROFILE.PeakMonth);
    PROFILE.HalfPeakOnsetMonth = string(PROFILE.HalfPeakOnsetMonth);
end

function SPATIAL = buildSpatialSeasonalComposites_F56(REG,PAIR,YEARS,SYSTEMS,TOPAZ_MONTHS)
% Mean May-referenced pairwise FWC contrast at every common grid cell.
    months = {'June','July','August','September'};
    SPATIAL = struct([]);

    for is = 1:numel(SYSTEMS)
        P = PAIR(PAIR.SystemIndex==is,:);
        nPair = height(P);
        assert(nPair>=3,'Too few pairs for spatial composite in %s.',SYSTEMS{is});

        common = REG(is).common;
        idsCommon = REG(is).ids(common);
        lon = mod(REG(is).lon(idsCommon)+180,360)-180;
        lat = REG(is).lat(idsCommon);

        nCell = numel(idsCommon);
        meanFWC = nan(nCell,4);

        for im = 1:4
            mo = 5+im;             % June=6 ... September=9
            idxMonth = find(TOPAZ_MONTHS==mo,1);
            idxMay = find(TOPAZ_MONTHS==5,1);
            assert(~isempty(idxMonth)&&~isempty(idxMay), ...
                'TOPAZ month index missing for spatial composite.');

            pairR = nan(nPair,nCell);
            for ip = 1:nPair
                iE = find(YEARS==P.YearEarlierTiming(ip),1);
                iL = find(YEARS==P.YearLaterTiming(ip),1);
                if isempty(iE)||isempty(iL), continue; end

                tEMay = (iE-1)*numel(TOPAZ_MONTHS)+idxMay;
                tLMay = (iL-1)*numel(TOPAZ_MONTHS)+idxMay;
                tEMon = (iE-1)*numel(TOPAZ_MONTHS)+idxMonth;
                tLMon = (iL-1)*numel(TOPAZ_MONTHS)+idxMonth;

                fEMay = double(REG(is).FWC01(common,tEMay));
                fLMay = double(REG(is).FWC01(common,tLMay));
                fEMon = double(REG(is).FWC01(common,tEMon));
                fLMon = double(REG(is).FWC01(common,tLMon));

                r = (fLMon-fEMon)-(fLMay-fEMay);
                pairR(ip,:) = r(:)'*1000; % mm freshwater-equivalent thickness
            end

            meanFWC(:,im) = mean(pairR,1,'omitnan')';
        end

        SPATIAL(is).System = SYSTEMS{is};
        SPATIAL(is).Month = months;
        SPATIAL(is).Lon = lon(:);
        SPATIAL(is).Lat = lat(:);
        SPATIAL(is).MeanFWC_mm = meanFWC;
        SPATIAL(is).Npairs = nPair;
        SPATIAL(is).Ncells = nCell;
    end
end

function beta = weightedSlope_F56(x,y,w)
% Weighted least-squares slope with intercept.
    x = x(:); y = y(:); w = w(:);
    good = isfinite(x)&isfinite(y)&isfinite(w)&w>0;
    beta = NaN;
    if nnz(good)<3||numel(unique(x(good)))<2, return; end

    x = x(good); y = y(good); w = w(good);
    sw = sum(w);
    xbar = sum(w.*x)/sw;
    ybar = sum(w.*y)/sw;
    den = sum(w.*(x-xbar).^2);
    if den<=0||~isfinite(den), return; end
    beta = sum(w.*(x-xbar).*(y-ybar))/den;
end

function tcSample = bootstrapTimingSample_F56(TIMING_SERIES,cohortMask,counts)
    tcSample = [];
    for iy = find(cohortMask(:))'
        if counts(iy)>0
            tcSample = [tcSample; ...
                repmat(TIMING_SERIES(iy),counts(iy),1)]; %#ok<AGROW>
        end
    end
end

function q = localPercentile_F56(x,p)
    x = sort(x(isfinite(x)));
    if isempty(x)
        q = NaN;
        return;
    end
    if numel(x)==1
        q = x(1);
        return;
    end
    pos = 1+(numel(x)-1)*p/100;
    lo = floor(pos);
    hi = ceil(pos);
    if lo==hi
        q = x(lo);
    else
        q = x(lo)+(pos-lo)*(x(hi)-x(lo));
    end
end
