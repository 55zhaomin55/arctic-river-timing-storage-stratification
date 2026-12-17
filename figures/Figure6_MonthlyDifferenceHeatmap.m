function Figure6_MonthlyDifferenceHeatmap()
% Figure 6: Monthly difference heatmaps.

D = loadShelfData();

T = D.SUMMARY_RAW;
systemNames = D.SYSTEMS;
outcomes = {'SSS','FWV01','HSI15'};
months = {'May','June','July','August','September'};
monthShort = {'May','Jun','Jul','Aug','Sep'};
cbLabels = {'PSU', ...
    'km^3', ...
    '10^{-4}/s^{2}'};
scale = [1 1 1e4];
letters = {'(a) SSS difference','(b) FWV difference','(c) HSI difference'};
FONT = 'Arial';

% Blue-negative / white-zero / orange-positive diverging palette.
cmap = divergingMap_F6(201);

canvasSize = [25 8.8];
fig = figure('Color','w','Renderer','painters','Units','centimeters', ...
    'Position',[1 1 canvasSize]);

% Reserve space for the system labels without changing the heatmap widths.
left = [0.167 0.432 0.697];
bottom = 0.22;
panelWidth = 0.192;
panelHeight = panelWidth*canvasSize(1)/canvasSize(2)*4/5;

for iv = 1:3
    panelPosition = [left(iv) bottom panelWidth panelHeight];
    ax = axes('Parent',fig,'Position',panelPosition);
    E = nan(4,5);

    for is = 1:4
        for im = 1:5
            q = T.SystemIndex==is & string(T.Outcome)==outcomes{iv} & ...
                string(T.Month)==months{im};
            if any(q)
                E(is,im) = T.MeanLaterMinusEarlier(find(q,1))*scale(iv);
            end
        end
    end

    lim = max(abs(E(:)),[],'omitnan');
    if isempty(lim) || ~isfinite(lim) || lim<=0, lim=1; end
    lim = lim*1.08;

    imagesc(ax,1:5,1:4,E);
    colormap(ax,cmap); caxis(ax,[-lim lim]);
    set(ax,'YDir','reverse','XLim',[0.5 5.5],'YLim',[0.5 4.5], ...
        'XTick',1:5,'XTickLabel',monthShort, ...
        'YTick',1:4,'YTickLabel',{}, ...
        'FontName',FONT,'FontSize',8.4,'LineWidth',0.8, ...
        'TickDir','out','Layer','top','Box','on');

    for xx = 0.5:1:5.5
        xline(ax,xx,'w-','LineWidth',1.25,'HandleVisibility','off');
    end
    for yy = 0.5:1:4.5
        yline(ax,yy,'w-','LineWidth',1.25,'HandleVisibility','off');
    end

    for is = 1:4
        for im = 1:5
            if ~isfinite(E(is,im)), continue; end
            frac = (E(is,im)+lim)/(2*lim);
            ci = max(1,min(201,round(frac*200)+1));
            rgb = cmap(ci,:);
            lum = 0.299*rgb(1)+0.587*rgb(2)+0.114*rgb(3);
            tc = [0.12 0.13 0.14];
            if lum<0.55, tc=[1 1 1]; end

            if abs(E(is,im))>=10
                txt = sprintf('%+.0f',E(is,im));
            else
                txt = sprintf('%+.2f',E(is,im));
            end
            text(ax,im,is,txt,'HorizontalAlignment','center', ...
                'VerticalAlignment','middle','FontName',FONT, ...
                'FontSize',8.2,'FontWeight','bold','Color',tc);
        end
    end

    title(ax,letters{iv},'FontName',FONT,'FontSize',11.5,'FontWeight','bold');
    if iv==1
        ax.YTickLabel = systemNames;
        ax.YAxis.FontSize = 7.1;
        ax.YAxis.FontWeight = 'bold';
    end

    cb = colorbar(ax);
    cb.Units = 'normalized';
    cb.Position = [left(iv)+panelWidth+0.010 bottom 0.011 panelHeight];
    ax.Position = panelPosition;
    cb.FontName = FONT;
    cb.FontSize = 7.5;
    ylabel(cb,cbLabels{iv},'FontName',FONT,'FontSize',8.0);
end

%% Export
exportPaperPng(fig, mfilename);
end

%% Local functions
function cmap = divergingMap_F6(n)
    cNeg=[47 105 148]/255; cMid=[0.985 0.985 0.975]; cPos=[202 105 67]/255;
    n1=floor(n/2); n2=n-n1;
    a=[linspace(cNeg(1),cMid(1),n1)',linspace(cNeg(2),cMid(2),n1)',linspace(cNeg(3),cMid(3),n1)'];
    b=[linspace(cMid(1),cPos(1),n2)',linspace(cMid(2),cPos(2),n2)',linspace(cMid(3),cPos(3),n2)'];
    cmap=[a;b];
end
