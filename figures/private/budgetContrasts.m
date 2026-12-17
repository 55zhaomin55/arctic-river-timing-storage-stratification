function [S,keys,M,C] = budgetContrasts(D,C,H)
% H=0 denotes the interior transport budget. H=20 or 30 selects profiles.
% Contrasts are later minus earlier timing, referenced to May.
state=rng; cleanup=onCleanup(@()rng(state)); %#ok<NASGU>
if H==0
    keys=["Qelapsed","NetOut","InteriorStore"];
    M=cell(4,2);
else
    keys=["Upper","Lower","Total"];
    M=cell(4,1);
end
rng(4512,'twister'); B=3000; ny=numel(D.YEARS); rows=cell(48,8); n=0;
for s=1:4
    if H==0
        k=C.TRANSPORT_MASK{s};
        inner=D.interior{s};
        z=reshape(C.CONV{s},numel(k),[]);
        ak=C.AREA_KM2{s}(k);
        flux=-reshape(ak(:)'*double(z(k(:),:))*1e-6,ny,6);
        qcum=D.discharge{s};
    else
        R=D.profile(s,H/10-1);
        assert(R.H==H && R.nCells>=20);
        upper=R.upper; lower=R.lower; layers=R.layers;
        M{s}=nan(numel(R.edges)-1,4);
    end
    P=D.PAIR5_DATA; P=P(P.SystemIndex==s,:);
    [ok,e]=ismember(P.YearEarlierTiming,D.YEARS); assert(all(ok));
    [ok,l]=ismember(P.YearLaterTiming,D.YEARS); assert(all(ok));
    W=weights(e,l,B);
    % Preserve v2 random-number sequence for each subsequent shelf.
    P10=D.PAIR10_DATA; P10=P10(P10.SystemIndex==s,:);
    weights(P10.YearEarlierTiming,P10.YearLaterTiming,B);
    for mo=6:9
        t=mo-3;
        contrast=@(v)(v(l,t)-v(l,2))-(v(e,t)-v(e,2));
        if H==0
            v=integrate(flux,2,t);
            Y=[contrast(qcum),v(l)-v(e),contrast(inner)];
            if mo==7 || mo==8
                A=pairMap(C.CONV{s},e,l,t);
                A(~k)=nan; M{s,mo-6}=A;
                check=-sum(A(k).*ak(:))*1e-6;
                assert(abs(check-mean(Y(:,2)))<1e-6*max(1,abs(check)),'Transport integral mismatch.');
                C.dX{s,mo-6}=pairMap(C.TX{s},e,l,t);
                C.dY{s,mo-6}=pairMap(C.TY{s},e,l,t);
            end
        else
            u=contrast(upper); d=contrast(lower);
            Y=[u,d,u+d];
            temp=layers(:,:,t)-layers(:,:,2);
            M{s}(:,mo-5)=mean(temp(:,l)-temp(:,e),2);
        end

        for c=1:3
            good=isfinite(Y(:,c)); mu=NaN; ci=[NaN NaN];
            if nnz(good)>=3
                w=W(:,good); vals=Y(good,c);
                mu=mean(vals); ci=interval((w*vals)./sum(w,2));
            end
            n=n+1; rows(n,:)={D.SYSTEMS{s},5,5,mo,char(keys(c)),mu,ci(1),ci(2)};
        end
    end
end
S=cell2table(rows,'VariableNames',{'System','MatchPct','Base','Month','Metric','Mean','MeanLow','MeanHigh'});
S.System=string(S.System); S.Metric=string(S.Metric);

end

function a=pairMap(z,e,l,t)
% Integrated from May monthly mean to target monthly mean. Pair average.
w=zeros(1,1,1,size(z,4)); w(2)=.5; w(t)=.5; w(3:t-1)=1;
v=sum(double(z(:,:,:,2:t)).*reshape(w(2:t),1,1,1,[]),4);
a=mean(v(:,:,l)-v(:,:,e),3);
end

function v=integrate(z,b,t)
% Monthly mean stocks: uniform within-month flux approximation.
v=0.5*(z(:,b)+z(:,t))+sum(z(:,b+1:t-1),2);
end

function W=weights(e,l,B)
[~,~,ids]=unique([e;l]); n=numel(e); p=max(ids);
cnt=accumarray([randi(p,p*B,1) repelem((1:B)',p)],1,[p B]);
W=(cnt(ids(1:n),:).*cnt(ids(n+1:end),:))';
end

function z=interval(v)
u=sort(v(isfinite(v))); z=[nan nan];
if numel(u)>=0.8*numel(v), z=interp1(linspace(0,1,numel(u)),u,[.025 .975]); end
end
