function clipMapLines(fig)
% Trim projected linework outside each fixed map panel before archiving.
% Preserve every segment that can intersect the frame plus a 2% margin.
% Ocean values, transport vectors, polygon fills and labels are untouched.
for line=reshape(findall(fig,'Type','line','Clipping','on'),1,[])
    x=line.XData; y=line.YData;
    if numel(x)<500 || ~isvector(x) || ~isempty(line.ZData), continue; end
    a=ancestor(line,'axes');
    if ~strcmp(a.XLimMode,'manual') || ~strcmp(a.YLimMode,'manual'), continue; end
    xl=a.XLim+[-.02 .02]*diff(a.XLim); yl=a.YLim+[-.02 .02]*diff(a.YLim);
    left=x<xl(1); right=x>xl(2); down=y<yl(1); up=y>yl(2);

    % A segment can be skipped if both ends lie beyond the same edge.
    % Omit a vertex only if both incident segments can be skipped.
    skip=(left(1:end-1)&left(2:end)) | (right(1:end-1)&right(2:end)) | ...
         (down(1:end-1)&down(2:end)) | (up(1:end-1)&up(2:end));
    omit=[true;skip(:)] & [skip(:);true];
    if ~any(omit), continue; end
    x(omit)=NaN; y(omit)=NaN;
    gap=isnan(x(:)); keep=~(gap & [false;gap(1:end-1)]);
    set(line,'XData',x(keep),'YData',y(keep));
end
end
