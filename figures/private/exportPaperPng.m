function exportPaperPng(fig, name, applyStyle)
% Apply the manuscript style once, retain editable map layers and render.
cfg = openresearch_config();
id = regexp(name,'^Figure[A-Z]?\d+','match','once');
assert(~isempty(id),'Unknown figure name: %s',name);
id = regexprep(id,'^FigureS','FigureA');
isMap = ismember(string(id),["Figure1","Figure2","Figure3","Figure9","Figure10"]);
if (nargin < 3 || applyStyle) && (~isMap || cfg.rebuild)
    fig.Color = 'white';
    ink = [0.18 0.21 0.24];
    for ax = reshape(findall(fig, 'Type', 'axes'), 1, [])
        ax.FontName = 'Arial';
        ax.Toolbar.Visible = 'off';
        if strcmp(ax.Visible, 'on')
            ax.XColor = ink;
            ax.YColor = ink;
            ax.TickDir = 'out';
            ax.GridAlpha = 0.13;
        end
    end
    for cb = reshape(findall(fig, 'Type', 'ColorBar'), 1, [])
        cb.FontName = 'Arial';
        cb.Color = ink;
        cb.TickDirection = 'out';
        cb.LineWidth = 0.65;
        cb.Box = 'off';
    end
    for lg = reshape(findall(fig, 'Type', 'Legend'), 1, [])
        lg.FontName = 'Arial';
        lg.TextColor = ink;
    end
end
drawnow;
if isMap && cfg.rebuild
    if ismember(string(id),["Figure9","Figure10"])
        clipMapLines(fig);
    end
    savefig(fig, fullfile(cfg.processedRoot,[id '.fig']));
end
out = fullfile(cfg.outputRoot,id);
exportgraphics(fig,[out '.png'],'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,[out '.pdf'],'ContentType','auto','Resolution',300,'BackgroundColor','white');
fprintf('Exported %s.png and .pdf\n',out);
end
