function report=score_final_cs(folder,g)
%SCORE_FINAL_CS Evaluate all five rows using the same native measurement times.
% Load model predictions only after completing the independent CS estimates.
names=["CS0","CS2","CS4","Proposed2","Proposed4"];
targets=["sgBD1718C","sgBD2324C","dABLA","dABLC"];
raw=["Two","Four"];
S=load(fullfile(g,'prepared.mat'),'evalIdx','ids','c2','c');
cal={S.c2,S.c};
C=readtable(fullfile(g,'curves.csv'),'TextType','string');
scores=nan(16,5); rmse=scores; curves=cell(4,4); audit=nan(12,5);
q=[]; idx=[]; lower=[]; nSamples=zeros(16,1);
for j=1:4
    tag="E"+j;
    file=load(fullfile(folder,tag+"_final.mat"),'result');
    r=file.result; nt=numel(r.time);
    assert(r.id==S.ids(S.evalIdx(j)) && r.tag==tag && isequal(r.labels(4:7),targets));
    nb=6+6*(j==1); qj=nan(nb,6); lowj=nan(nb,3); Y=zeros(nt,4,5);
    for u=1:3
        x=r.models{u}; qj(:,u+1)=x.load_kN; lowj(:,u)=x.lower100_kN;
        Y(:,:,u)=x.prediction(:,4:7);
        if u==1
            assert(isempty(x.bearing) && x.step_s==.02 && all(x.noise==.2));
        else
            c=cal{u-1};
            assert(numel(x.bearing)==10*(u-1)+3 && abs(x.step_s-.2)<1e-10);
            % Repeating development with a different BLAS thread count can
            % change the last digits of the reference residuals.
            assert(norm(x.noise(:)-reshape(c.noise(1:3),3,1),inf)<1e-9);
        end
        z=x.diagnostics;
        audit(3*(j-1)+u,:)=[z.start_kN z.synthetic_kN z.relativeGap z.loadKKT z.kktAll];
    end
    for m=1:2
        a=load(fullfile(g,r.id+"_"+raw(m)+"_predictions.mat"),'M916'); a=a.M916;
        assert(max(abs(a.time_s(:)-r.time))<1e-7);
        if m==1
            qj(:,1)=a.bogie_nominal_kN(:);
        else
            assert(max(abs(a.bogie_nominal_kN(:)-qj(:,1)))<1e-6);
        end
        qj(:,4+m)=a.bogie_kN(:); Y(:,:,3+m)=a.raw_target_mean;
    end
    q=[q;qj]; lower=[lower;lowj]; idx=[idx;repmat(j,nb,1),(1:nb)']; %#ok<AGROW>
    V=load(fullfile(g,r.id+"_validation.mat"));
    assert(isequal(reshape(string(V.labels),1,[]),targets));
    for k=1:4
        keep=V.native_score_mask{k};
        meas=V.native_truth{k}(keep); meas=meas(:);
        ts=V.native_time{k}(keep);ts=ts(:); span=max(meas)-min(meas);
        assert(span>0 && all(diff(ts)>0) && numel(meas)>8);
        pred=rb_project(reshape(Y(:,k,:),nt,[]),r.time,ts,V.validation_cutoff_Hz(k));
        assert(all(isfinite(pred),'all'));
        for m=1:2
            rec=C(C.event==tag & C.target==targets(k) & C.model==raw(m),:);
            assert(height(rec)==numel(ts) && max(abs(rec.measured-meas))<1e-6);
            assert(max(abs(rec.time_s-(ts-r.entry)))<1e-6 && max(abs(rec.full-pred(:,3+m)))<1e-6);
        end
        t=4*(j-1)+k; nSamples(t)=numel(ts);
        rmse(t,:)=sqrt(mean((pred-meas).^2,1)); scores(t,:)=100*rmse(t,:)/span;
        curves{j,k}=[ts-r.entry,meas,pred];
    end
end
assert(all(q(:,2:end)>=120-1e-6,'all') && all(q(:,2:end)<=440+1e-6,'all') && size(q,1)==30);
st=mod(0:15,4)<2; assert(nnz(st)==8 && nnz(~st)==8 && all(isfinite(scores),'all'));
medians=table(["CS";"CS";"CS";"Proposed";"Proposed"],[0;2;4;2;4],...
    median(scores(st,:),1)',median(scores(~st,:),1)',...
    'VariableNames',{'Method','BearingsWithFittedMovement','Strain_pct','Displacement_pct'});
% The zero denotes the CS baseline without a fitted bearing term.
perHistory=table(repelem(("E"+(1:4))',4),repmat(targets',4,1),nSamples,...
    'VariableNames',{'Passage','Target','Samples'});
perHistory=[perHistory array2table(scores,'VariableNames',cellstr(names))];
loads=array2table([idx q lower],'VariableNames',cellstr(["Passage","Bogie","Workshop",names,"CS0_100","CS2_100","CS4_100"]));
report=struct('methods',names,'loads',q,'lower',lower,'errors',scores,'rmse',rmse,...
    'summary',medians,'auditMax',max(audit),'sensors',targets);
save(fullfile(folder,'KW51_final_comparison.mat'),'report','loads','medians','scores','rmse','audit','curves','names','-v7');
writetable(perHistory,fullfile(folder,'history_NRMSE_pct.csv'));
writetable(loads,fullfile(folder,'bogie_loads_kN.csv'));
writetable(medians,fullfile(g,'Table_04_CS_NRMSE_pct.csv'));
disp(medians);
end
