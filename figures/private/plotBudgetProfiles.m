function fig=plotBudgetProfiles(H,outputName)
cfg=openresearch_config();
[D,C]=budgetData(cfg,false);
[S,keys,sections]=budgetContrasts(D,C,H);
if H==20
    id='Figure11'; panelA='(a) Vertical salinity differences'; panelB='(b) Layer-integrated FWV differences';
else
    id='FigureA3'; panelA='(a) Salinity difference'; panelB='(b) FWV difference';
end
writetable(S,fullfile(cfg.outputRoot,[id '_budget.csv']));
edges=D.profile(1,H/10-1).edges;
profiles=cell(4,1);
for s=1:4
    R=D.profile(s,H/10-1);
    assert(isequal(edges,R.edges));
    profiles{s}=table(repmat(string(D.SYSTEMS{s}),numel(edges)-1,1), ...
        edges(1:end-1),edges(2:end),sections{s}(:,1),sections{s}(:,2),sections{s}(:,3),sections{s}(:,4),...
        'VariableNames',{'System','Top_m','Bottom_m','Jun_PSU','Jul_PSU','Aug_PSU','Sep_PSU'});
end
writetable(vertcat(profiles{:}),fullfile(cfg.outputRoot,[id '_salinity.csv']));

allValues=abs(vertcat(sections{:}));
lim=max(.1,ceil(max(allValues(:))*10)/10);
cm=interp1([0 .24 .5 .76 1],[32 77 134;105 174 207;249 248 243;235 153 106;168 51 43]/255,linspace(0,1,257)');
fig=figure('Color','w','Units','centimeters','Position',[1 1 21 20],'Renderer','painters');
for s=1:4
 y=.76-(s-1)*.216;
 ax=axes('Parent',fig,'Position',[.118 y .405 .19]); hold(ax,'on');
 for m=1:4
   for k=1:numel(edges)-1
     patch(ax,m+[-.5 .5 .5 -.5],edges([k k k+1 k+1]),sections{s}(k,m),'EdgeColor','none','CDataMapping','scaled');
   end
 end
 colormap(ax,cm); caxis(ax,[-lim lim]);
 set(ax,'YDir','reverse','XLim',[.5 4.5],'YLim',[0 H],'XTick',1:4,'YTick',0:5:H,...
   'FontName','Arial','FontSize',8,'Box','on','Layer','top','LineWidth',.7);
 yline(ax,10,'--','Color',[.16 .18 .2],'LineWidth',1);
 yline(ax,15,':','Color',[.2 .22 .24],'LineWidth',1);
 ylabel(ax,'Depth (m)');
 if s==4, xticklabels(ax,{'Jun','Jul','Aug','Sep'}); else, xticklabels(ax,{}); end
 text(ax,-.227,.5,strrep(D.SYSTEMS{s},'-','–'),'Units','normalized','Rotation',90,...
   'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',8,'FontName','Arial','FontWeight','bold');
 if s==1, title(ax,panelA,'FontSize',9.5); end
 budgetCombo(fig,[.625 y .356 .19],S,D.SYSTEMS{s},keys,s,...
  {'0–10 m',sprintf('10–%d m',H),sprintf('0–%d m',H)},[.13 .17 .2]);
 if s==1, title(gca,panelB,'FontSize',9.5); end
end
budgetScale(fig,cm,lim,[.138 .03 .365 .011],'Salinity difference (PSU)');
exportPaperPng(fig,outputName);
end
