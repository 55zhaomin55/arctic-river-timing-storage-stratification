function drawBasinRivers(segments)
% Axes clipping keeps each river trace within the existing map crop.
for i = 1:numel(segments)
    line = segments{i};
    m_line(line(1,:),line(2,:),'color',[0.17 0.39 0.54], ...
        'linewidth',0.86,'clipping','on');
end
end
