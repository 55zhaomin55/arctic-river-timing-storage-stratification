function Figure5_MonthlyOceanContrasts()
% Figure 5: Monthly ocean contrasts.

D = loadShelfData();

T = D.SUMMARY_RAW;
systemNames = D.SYSTEMS;

OUTCOMES = {'SSS','FWV01','HSI15'};
MONTHS = {'May','June','July','August','September'};
MONTH_SHORT = {'May','Jun','Jul','Aug','Sep'};

COL_TITLES = { ...
    '(a) SSS', ...
    '(b) FWV', ...
    '(c) HSI'};

SCALE = [1 1 1e4];
COLORS = [ ...
     48 107 149; ...
    200 113  76; ...
    100 150 135; ...
    151 128 171]/255;
MARKERS = {'o','s','^','d'};
FONT = 'Arial';

%% Figure canvas: shorter and more compact than the previous version.
fig = figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[1 1 22 16.5]);

tl = tiledlayout(fig,4,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

x = 1:5;

for is = 1:4
    for iv = 1:3
        ax = nexttile(tl,(is-1)*3+iv);
        hold(ax,'on');

        q = T.SystemIndex==is & string(T.Outcome)==OUTCOMES{iv};
        R = T(q,:);

        % Ensure the monthly records are ordered May-September.
        mIndex = nan(height(R),1);
        for k = 1:height(R)
            mIndex(k) = find(strcmp(MONTHS,char(R.Month(k))),1);
        end
        [mIndex,ord] = sort(mIndex);
        R = R(ord,:);

        y  = R.MeanLaterMinusEarlier* SCALE(iv);
        lo = R.CI95Low             * SCALE(iv);
        hi = R.CI95High            * SCALE(iv);

        % Panel-specific y range: retain the complete CI and include zero.
        allPanelValues = [y(:);lo(:);hi(:);0];
        lim = niceSymmetricLimit_F5(allPanelValues,1.08);

        % Strong zero reference line.
        yline(ax,0,'--','Color',[0.06 0.07 0.08], ...
            'LineWidth',2.05,'HandleVisibility','off');

        % Monthly mean trajectory.
        plot(ax,x,y,'-','Color',COLORS(is,:), ...
            'LineWidth',1.55,'HandleVisibility','off');

        % Bootstrap 95% intervals.
        for im = 1:5
            if ~all(isfinite([y(im),lo(im),hi(im)]))
                continue;
            end

            plot(ax,[x(im) x(im)],[lo(im) hi(im)],'-', ...
                'Color',COLORS(is,:),'LineWidth',1.15, ...
                'HandleVisibility','off');

            cap = 0.075;
            plot(ax,[x(im)-cap x(im)+cap],[lo(im) lo(im)],'-', ...
                'Color',COLORS(is,:),'LineWidth',1.0, ...
                'HandleVisibility','off');
            plot(ax,[x(im)-cap x(im)+cap],[hi(im) hi(im)],'-', ...
                'Color',COLORS(is,:),'LineWidth',1.0, ...
                'HandleVisibility','off');
        end

        % Larger markers.
        plot(ax,x,y,MARKERS{is},'LineStyle','none', ...
            'MarkerSize',8.6, ...
            'MarkerFaceColor',COLORS(is,:), ...
            'MarkerEdgeColor','w', ...
            'LineWidth',0.85, ...
            'HandleVisibility','off');

        set(ax,'XLim',[0.72 5.28], ...
            'YLim',[-lim lim], ...
            'XTick',x, ...
            'XTickLabel',MONTH_SHORT, ...
            'YTick',[-lim 0 lim], ...
            'FontName',FONT, ...
            'FontSize',7.8, ...
            'LineWidth',0.8, ...
            'TickDir','out', ...
            'Layer','top', ...
            'Box','on','Fontweight','bold');

        ytickformat(ax,'%g');
        ax.XGrid = 'on';
        ax.YGrid = 'off';
        ax.GridAlpha = 0.10;
        ax.GridLineStyle = '-';

        % Column titles.
        if is==1
            title(ax,COL_TITLES{iv}, ...
                'FontName',FONT,'FontSize',12,'FontWeight','bold');
        end

        % Basin names appear only as row labels on the first column.
        if iv==1
            ylabel(ax,systemNames{is}, ...
                'FontName',FONT,'FontSize',8.7,'FontWeight','bold');
        end

        % Month labels only on the bottom row.
        if is<4
            ax.XTickLabel = [];
        else
            xlabel(ax,'Month','FontName',FONT,'FontSize',8.2,'FontWeight','bold');
        end
    end
end

%% Export
exportPaperPng(fig, mfilename);
end

%% Local functions
function lim = niceSymmetricLimit_F5(values,padding)
    values = values(isfinite(values));
    if isempty(values)
        lim = 1;
        return;
    end

    raw = max(abs(values))*padding;
    if ~isfinite(raw)||raw<=0
        lim = 1;
        return;
    end

    exponent = floor(log10(raw));
    base = 10^exponent;
    candidates = [1 1.25 1.5 2 2.5 3 4 5 6 8 10]*base;
    k = find(candidates>=raw,1,'first');

    if isempty(k)
        lim = 10*base;
    else
        lim = candidates(k);
    end
end
