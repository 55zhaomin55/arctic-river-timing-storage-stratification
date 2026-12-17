function network = loadVisibleBasinRivers(file, basins, basinGroups)
% Read Natural Earth river lines and retain the vertices within each basin.
rivers = shaperead(file);
featureClass = string({rivers.featurecla});
rivers = rivers(startsWith(strtrim(featureClass),"River",'IgnoreCase',true));
assert(~isempty(rivers),'No river features were found in %s.',file);
riverNames = strtrim(erase(string({rivers.name}),char(0)));
mainChannels = ["Mackenzie","Kolyma","Lena","Yenisey","Ob"];
network = cell(size(basinGroups));

for group = 1:numel(basinGroups)
    segments = {};
    for basin = basinGroups{group}
        polygon = basins{basin};
        centre = median(polygon(1,:), 'omitnan');
        polyLon = centre + mod(polygon(1,:)-centre+180,360)-180;
        polyLat = polygon(2,:);
        south = min(polyLat);
        north = max(polyLat);
        west = min(polyLon);
        east = max(polyLon);
        for k = 1:numel(rivers)
            lon = centre + mod(rivers(k).X-centre+180,360)-180;
            lat = rivers(k).Y;
            if ~any(lon>=west & lon<=east & lat>=south & lat<=north)
                continue;
            end
            % Preserve the measured main channel near the coast, where the
            % catchment outline can end upstream of the mapped river line.
            if strcmpi(riverNames(k),mainChannels(basin))
                segments{end+1} = [lon;lat]; %#ok<AGROW>
                continue;
            end

            inside = inpolygon(lon,lat,polyLon,polyLat);
            if ~any(inside(1:end-1) & inside(2:end))
                continue;
            end
            lon(~inside) = NaN;
            lat(~inside) = NaN;
            segments{end+1} = [lon;lat]; %#ok<AGROW>
        end
    end
    network{group} = segments;
end
end
