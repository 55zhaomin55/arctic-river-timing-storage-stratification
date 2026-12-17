function T = write_table_a2(folder)
%WRITE_TABLE_A2 Combine transport estimates and the >=20 m layer budget.
A = readtable(fullfile(folder,'Figure10_budget.csv'),'TextType','string');
B = readtable(fullfile(folder,'Figure11_budget.csv'),'TextType','string');
data = [A; B];
data = data(data.MatchPct==5 & data.Base==5 & ismember(data.Month,7:9),:);
T = data(data.Metric=="Qelapsed",{'System','Month'});
assert(height(unique(T))==12 && height(T)==12,'Expected four systems by three months.');
metrics = ["Qelapsed","NetOut","Upper","Lower","Total"];
names = ["RiverInput","NetExport","FWV_0_10m","FWV_10_20m","FWV_0_20m"];
for i = 1:numel(metrics)
    rows = data(data.Metric==metrics(i),:);
    [found,j] = ismember(T(:,1:2),rows(:,{'System','Month'}));
    assert(all(found) && height(rows)==height(T),'Missing or duplicated budget rows.');
    T.(names(i)+"_km3") = rows.Mean(j);
    T.(names(i)+"_CIExcludesZero") = rows.MeanLow(j)>0 | rows.MeanHigh(j)<0;
end
assert(all(abs(T.FWV_0_10m_km3+T.FWV_10_20m_km3-T.FWV_0_20m_km3)<1e-8));
writetable(T,fullfile(folder,'TableA2.csv'));
end
