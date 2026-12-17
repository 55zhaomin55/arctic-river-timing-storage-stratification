function budgetScale(fig,cm,lim,where,label)
ax=axes('Parent',fig,'Position',[.01 .01 .001 .001],'Visible','off');
colormap(ax,cm); caxis(ax,[-lim lim]); cb=colorbar(ax,'southoutside');
cb.Units='normalized'; cb.Position=where; cb.Ticks=linspace(-lim,lim,5);
cb.FontName='Arial';cb.FontSize=7.4;cb.Box='off';
cb.Label.String=label; cb.Label.FontSize=8.2; cb.Label.FontName='Arial';
end
