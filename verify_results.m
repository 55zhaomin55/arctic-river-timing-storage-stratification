function verify_results(folder)
%VERIFY_RESULTS Compare recalculated result tables with the reference release.
cfg = openresearch_config();
if nargin==0, folder = cfg.outputRoot; end
ref = fullfile(cfg.repoRoot,'data','reference');
files = dir(fullfile(ref,'*.csv'));
assert(~isempty(files),'Missing reference tables.');
for f = files'
    a = readtable(fullfile(ref,f.name),'TextType','string','VariableNamingRule','preserve');
    b = readtable(fullfile(folder,f.name),'TextType','string','VariableNamingRule','preserve');
    assert(isequal(size(a),size(b)) && isequal(a.Properties.VariableNames,b.Properties.VariableNames), ...
        'Table shape or fields differ for %s.',f.name);
    for i = 1:width(a)
        x = a{:,i}; y = b{:,i};
        if isnumeric(x) && isnumeric(y)
            ok = (abs(x-y) <= 1e-9*max(1,abs(x))) | (isnan(x)&isnan(y)) | (x==y);
            assert(all(ok,'all'),'Numerical mismatch in %s column %d.',f.name,i);
        else
            assert(isequaln(x,y),'Text mismatch in %s column %d.',f.name,i);
        end
    end
end
for id = [string(1:12),"A1","A2","A3"]
    for ext = [".pdf",".png"]
        f = dir(fullfile(folder,"Figure"+id+ext));
        assert(isscalar(f) && f.bytes>0,'Missing Figure%s%s.',id,ext);
    end
end
fprintf('Checked %d result tables and 15 PNG/PDF pairs.\n',numel(files));
end
