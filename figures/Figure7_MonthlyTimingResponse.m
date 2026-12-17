function Figure7_MonthlyTimingResponse()
% Figure 7: Monthly timing response.

D = loadShelfData();

S = D.SUMMARY_TIMING;
P = D.PROFILE_TIMING;
systemNames = D.SYSTEMS;

OUTCOMES = {'SSS','FWV01','HSI15'};
MONTHS = {'June','July','August','September'};
MONTH_SHORT = {'Jun','Jul','Aug','Sep'};
TITLES = {'(a) SSS','(b) FWV','(c) HSI'};
CB_LABELS = {'PSU per Timing IQR', ...
    'km^3 per Timing IQR', ...
    '10^{-4}/s^{2} per Timing IQR'};
SCALE = [1 1 1e4];
FONT = 'Arial';

CMAP = divergingMap_F7_RAW(201);

%% Figure canvas and carefully aligned axes/colorbars
fig = figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[1 1 24 9.9]);

AX_POS = [ ...
    0.170 0.235 0.190 0.625; ...
    0.437 0.235 0.190 0.625; ...
    0.705 0.235 0.190 0.625];

CB_POS = [ ...
    0.369 0.235 0.012 0.625; ...
    0.636 0.235 0.012 0.625; ...
    0.904 0.235 0.012 0.625];

for iv = 1:3
    ax = axes('Parent',fig,'Position',AX_POS(iv,:));
    hold(ax,'on');

    E = nan(4,4);
    LO = nan(4,4);
    HI = nan(4,4);

    for is = 1:4
        for im = 1:4
            q = S.QMatchPercent==5 & S.SystemIndex==is & ...
                string(S.Outcome)==OUTCOMES{iv} & ...
                string(S.Month)==MONTHS{im};

            if any(q)
                k = find(q,1);
                E(is,im)  = S.Effect_perTimingIQR(k)*SCALE(iv);
                LO(is,im) = S.CI95Low(k)*SCALE(iv);
                HI(is,im) = S.CI95High(k)*SCALE(iv);
            end
        end
    end

    lim = max(abs(E(:)),[],'omitnan');
    if isempty(lim)||~isfinite(lim)||lim<=0
        lim = 1;
    end
    lim = lim*1.12;

    imagesc(ax,1:4,1:4,E);
    colormap(ax,CMAP);
    caxis(ax,[-lim lim]);

    set(ax,'YDir','reverse','XLim',[0.5 4.5],'YLim',[0.5 4.5], ...
        'XTick',1:4,'XTickLabel',MONTH_SHORT, ...
        'YTick',1:4,'FontName',FONT,'FontSize',8.2, ...
        'LineWidth',0.85,'TickDir','out','Layer','top','Box','on');

    % Show shelf names only on the first panel. No generic "Shelf system" label.
    if iv==1
        set(ax,'YTickLabel',systemNames);
        ax.FontWeight = 'bold';
    else
        set(ax,'YTickLabel',[]);
        ax.FontWeight = 'bold';
    end

    % Thin white cell boundaries.
    for xx = 0.5:1:4.5
        xline(ax,xx,'w-','LineWidth',1.2,'HandleVisibility','off');
    end
    for yy = 0.5:1:4.5
        yline(ax,yy,'w-','LineWidth',1.2,'HandleVisibility','off');
    end

    % Cell values, onset, peak and bootstrap-direction markers.
    for is = 1:4
        pr = P(P.QMatchPercent==5 & P.SystemIndex==is & ...
            string(P.Outcome)==OUTCOMES{iv},:);

        peakIdx = [];
        onsetIdx = [];
        if ~isempty(pr)
            peakIdx = find(strcmp(MONTHS,char(pr.PeakMonth(1))),1);
            onsetIdx = find(strcmp(MONTHS,char(pr.HalfPeakOnsetMonth(1))),1);
        end

        for im = 1:4
            if ~isfinite(E(is,im))
                continue;
            end

            frac = (E(is,im)+lim)/(2*lim);
            ci = max(1,min(size(CMAP,1),round(frac*(size(CMAP,1)-1))+1));
            rgb = CMAP(ci,:);
            lum = 0.299*rgb(1)+0.587*rgb(2)+0.114*rgb(3);
            textColor = [0.12 0.13 0.14];
            if lum<0.55
                textColor = [1 1 1];
            end

            text(ax,im,is,sprintf('%+.2f',E(is,im)), ...
                'HorizontalAlignment','center','VerticalAlignment','middle', ...
                'FontName',FONT,'FontSize',8.0,'FontWeight','bold', ...
                'Color',textColor);

            % Bootstrap interval excludes zero.
            if isfinite(LO(is,im)) && isfinite(HI(is,im)) && ...
                    (LO(is,im)>0 || HI(is,im)<0)
                plot(ax,im+0.34,is-0.31,'ko','MarkerFaceColor','k', ...
                    'MarkerSize',3.6,'HandleVisibility','off');
            end

            % Descriptive half-peak onset.
            if ~isempty(onsetIdx) && im==onsetIdx
                plot(ax,im-0.34,is-0.31,'k^','MarkerFaceColor','k', ...
                    'MarkerSize',4.6,'HandleVisibility','off');
            end

            % Peak month.
            if ~isempty(peakIdx) && im==peakIdx
                rectangle(ax,'Position',[im-0.48,is-0.48,0.96,0.96], ...
                    'EdgeColor',[0.08 0.08 0.08],'LineWidth',1.6, ...
                    'FaceColor','none');
            end
        end
    end

    % Highlight September consistently in all three panels.
    rectangle(ax,'Position',[3.51 0.51 0.98 3.98], ...
        'EdgeColor',[0.72 0.22 0.12],'LineWidth',1.7,'FaceColor','none');

    title(ax,TITLES{iv},'FontName',FONT,'FontSize',10.2, ...
        'FontWeight','bold');

    set(ax,'TickLength',[0.012 0.012]);
    grid(ax,'off');

    cb = colorbar(ax);
    cb.Position = CB_POS(iv,:);
    cb.FontName = FONT;
    cb.FontSize = 7.4;
    ylabel(cb,CB_LABELS{iv},'FontName',FONT,'FontSize',7.8);
end

%% Export
exportPaperPng(fig, mfilename);
end

%% Local functions
function cmap = divergingMap_F7_RAW(n)
    cNeg = [47 105 148]/255;
    cMid = [0.985 0.985 0.975];
    cPos = [202 105 67]/255;

    n1 = floor(n/2);
    n2 = n-n1;

    a = [linspace(cNeg(1),cMid(1),n1)', ...
         linspace(cNeg(2),cMid(2),n1)', ...
         linspace(cNeg(3),cMid(3),n1)'];
    b = [linspace(cMid(1),cPos(1),n2)', ...
         linspace(cMid(2),cPos(2),n2)', ...
         linspace(cMid(3),cPos(3),n2)'];
    cmap = [a;b];
end
