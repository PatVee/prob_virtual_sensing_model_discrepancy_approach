function kw_interval_checks(g,out)
M=matfile(fullfile(g,'prepared.mat')); c=M.c; ids=M.ids; ie=M.evalIdx;
C=table(); P=table(); S=readtable(fullfile(out,'scores.csv'),'TextType','string');
for j=1:4
    event="E"+j; id=string(ids(ie(j)));
    a=M.ev(1,ie(j)); e=a{1}; p=e.p; assert(p.isEval && isempty(p.disp));
    base=load(fullfile(g,id+"_Four_predictions.mat"),'M916');
    state=[base.M916.bogie_kN(:)/200;base.M916.bearing_coefficients(:)];
    % Reconstitute the archived fitted residual, including modal correction,
    % on the likelihood grid exactly as in kw51_temporal_likelihood.
    idx=1:10:numel(p.t); assert(abs(median(diff(p.t))*10-.2)<1e-7);
    f=matfile(fullfile(fileparts(out),'inputs',event+".mat"));
    R=reshape(permute(f.delta(:,idx,1:3),[1 3 2]),916,[]);
    mr=mean(R,1)'; A=(R'-mr)/sqrt(916);
    X=cat(3,e.H,e.Z).*reshape([repmat(c.scale,1,5),1,1],1,7,1);
    xr=reshape(permute(X(idx,1:3,:),[2 1 3]),[],numel(state));
    y=reshape(p.ref(idx,:)',[],1);
    L=chol(A*A'+kron(eye(numel(idx)),diag(c.noise(1:3).^2)),'lower');
    beta=A'*(L'\(L\(y-mr-xr*state)));
    residual=reshape(y-mr-xr*state-A*beta,3,[])';
    for gauge=1:3
        cc=corrcoef(residual(1:end-1,gauge),residual(2:end,gauge));
        lag10=cc(1,2); C=[C;table(event,id,gauge,lag10)]; %#ok<AGROW>
    end
    v=load(fullfile(out,event+"_intervals.mat"),'timepoints'); T=v.timepoints;
    for target=unique(T.target,'stable')'
        a=T(T.setting=="primary" & T.target==target,:);
        b=T(T.setting=="quantiles" & T.target==target,:);
        assert(isequal(a.t,b.t) && all(a.hi>a.lo) && all(b.hi>b.lo));
        d=100*abs([b.lo-a.lo,b.hi-a.hi])./(a.hi-a.lo);
        avgEndpointShiftPct=mean(max(d,[],2));
        [maxEndpointShiftPct,k]=max(d,[],'all'); [r,col]=ind2sub(size(d),k);
        ts=a.t(r); whichSide=["lower","upper"]; side=whichSide(col);
        cov0=S.coverage_pct(S.event==event & S.target==target & S.setting=="primary");
        covQ=S.coverage_pct(S.event==event & S.target==target & S.setting=="quantiles");
        P=[P;table(event,id,target,avgEndpointShiftPct,maxEndpointShiftPct,ts,side,cov0,covQ)]; %#ok<AGROW>
    end
end
writetable(P,fullfile(out,'endpoint_checks.csv'));writetable(C,fullfile(out,'lag_one.csv'));
save(fullfile(out,'interval_diagnostics.mat'),'P','C');
fprintf('MEDIAN LAG 1 %g range [%.5f %.5f]\n',median(C.lag10),min(C.lag10),max(C.lag10));disp(C)
fprintf('Max shift %% width %g maximum abs coverage delta %g\n',max(P.maxEndpointShiftPct),max(abs(P.cov0-P.covQ)));
disp(P(:,{'event','target','maxEndpointShiftPct','side','cov0','covQ'}));
end
