function budgetCombo(fig,pos,S,systemName,keys,r,labels,lineColour)
ax=axes('Tag','budgetSeries','Parent',fig,'Position',pos); hold(ax,'on');
vals=nan(4,3); marked=false(4,3);
for c=1:3
 u=sortrows(S(S.System==string(systemName)&S.Metric==keys(c),:),'Month');
 assert(isequal(u.Month,(6:9)'));
 vals(:,c)=u.Mean;
 marked(:,c)=u.MeanLow.*u.MeanHigh>0;
end
xx=(1:4)'; blue=[54 123 168]/255; orange=[216 133 76]/255;
bars=bar(ax,xx,vals(:,1:2),.89,'grouped','EdgeColor','none');
bars(1).FaceColor=blue; bars(2).FaceColor=orange;
yline(ax,0,'-','Color',[.30 .33 .36],'LineWidth',.95,'HandleVisibility','off');
ln=plot(ax,xx,vals(:,3),'-d','Color',lineColour,'LineWidth',1.5,...
 'MarkerSize',4.8,'MarkerFaceColor',lineColour,'MarkerEdgeColor','w');
low=min([0;vals(:)]); high=max([0;vals(:)]); span=max(high-low,1e-5);
set(ax,'XLim',[.5 4.5],'XTick',1:4,'YLim',[low-.19*span high+.19*span],...
 'Box','on','FontName','Arial','FontSize',8,'LineWidth',.7,'YGrid','on','GridAlpha',.14);
if r==4, xticklabels(ax,{'Jun','Jul','Aug','Sep'}); else, xticklabels(ax,{});end
ylabel(ax,'km^{3}','FontSize',8.5);
drawnow;
for c=1:3
 if c<3, xs=bars(c).XEndPoints(:); else, xs=xx;end
 for t=find(marked(:,c))'
  text(ax,xs(t),vals(t,c)+sign(vals(t,c))*.069*span,'*','FontSize',10,...
   'Color',[.13 .15 .16],'HorizontalAlignment','center','VerticalAlignment','middle');
 end
end
if r==1
 lg=legend(ax,[bars(1),bars(2),ln],labels,'Orientation','horizontal',...
 'Box','off','FontName','Arial','FontSize',7.7,'AutoUpdate','off');
 lg.ItemTokenSize=[13 9]; lg.Units='normalized';
 lp=lg.Position; lp(1)=pos(1)+(pos(3)-lp(3))/2; lp(2)=.029; lg.Position=lp;
 ax.Position=pos;
end

% These axes are regenerated even when starting from archived geography.
ax.Toolbar.Visible='off';
ax.XColor=[.18 .21 .24]; ax.YColor=ax.XColor;
ax.TickDir='out'; ax.GridAlpha=.13;
if r==1, lg.TextColor=ax.XColor; end
end
