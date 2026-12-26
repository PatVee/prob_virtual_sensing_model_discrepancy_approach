function g20_score(out)
load(fullfile(out,'prepared.mat'),'archives','evalIdx','ids','P','A');
names=["sgBD1718C","sgBD2324C","dABLA","dABLC"];
files=dir(fullfile(out,'*_predictions.mat'));assert(numel(files)==9 && numel(dir(fullfile(out,'*_Blueprint.mat')))==4,'Run predictions first');
stage=tempname;mkdir(stage);clean=onCleanup(@()rmdir(stage,'s'));
cat=kw51bearingio.catalog(archives,stage,cellstr(ids(evalIdx)));
scores=table;curves=table;loads=table;conv=table;
for j=1:4
 i=evalIdx(j);p=P{i};e="E"+j;id=p.id;assert(strcmp(cat(j).event_id,id)&&isempty(p.disp));E=A{i};
 E.rail_offsets_s=p.oldOffsets; V=kw51_validation_packet(cat(j).path,E,p.scoreKin,cellstr(names));
 kwpe_save_mat(fullfile(out,[id '_validation.mat']),V);
 T=readtable(fullfile(out,[id '_Four_convergence.csv']),'TextType','string');T.event=repmat(e,height(T),1);conv=[conv;T];
 for m=["Blueprint" "Four" "Two" "Early"]
  if j>1 && m=="Early",continue;end
  if m=="Blueprint"
   b=load(fullfile(out,[id '_Blueprint.mat']));assert(b.diagnostics.passed);
   [~,h]=kw916_score(V,p.t,b.pred,b.paths,names);rho=NaN;ess=min(b.diagnostics.min_tail_ess,b.diagnostics.min_bulk_ess);
  else
   a=load(fullfile(out,string(id)+"_"+m+"_predictions.mat"));f=a.M916;nq=numel(f.bogie_kN);assert(nq==numel(p.at)/2);
   u=f.posterior_cov;R=u./sqrt(diag(u)*diag(u)');rho=max(abs(R(1:nq,nq+1:end)),[],'all');ess=f.quadrature_ess;
   loads=[loads;table(repmat(e,nq,1),repmat(m,nq,1),(1:nq)',f.bogie_nominal_kN(:),f.bogie_kN(:),f.bogie_limits_kN(:,1),f.bogie_limits_kN(:,2),'VariableNames',{'event','model','bogie','nominal','estimated','lo','hi'})];
  end
  for k=1:4
   t=names(k);ts=V.native_time{k}(:);keep=V.native_score_mask{k};n=nnz(keep);assert(n>8);
   noShift=NaN(size(ts));z=noShift;
   if m=="Blueprint"
    rec=h.(t);x=rec.predicted;lo=rec.lower95;hi=rec.upper95;
    L=rb_project(b.loadTerm(:,k+3),p.t,ts,V.validation_cutoff_Hz(k));
   else
    rec=f.(t);assert(isequal(ts,rec.t(:)));x=rec.mean;lo=rec.lower;hi=rec.upper;z=a.M0.(t).mean;L=f.load_term{k};
    if m~="Two" && k>=3,noShift=f.without_shift{k};end
   end
   y=V.native_truth{k}(keep);x=x(keep);lo=lo(keep);hi=hi(keep);L=L(keep);z=z(keep);noShift=noShift(keep);
   span=max(y)-min(y);rm=@(v)sqrt(mean((v-y).^2));C=corrcoef(y,x);assert(all(isfinite([x y lo hi L]),'all')&&all(hi>=lo));
   scores=[scores;table(e,m,t,n,rm(x),rm(x)/span,C(1,2),mean(y>=lo & y<=hi),mean(hi-lo)/span,rm(L),rm(z)/span,rm(noShift)/span,rho,ess,'VariableNames',{'event','model','target','n','RMSE','NRMSE','r','coverage','width','load_rmse','control_nrmse','unshifted_nrmse','max_corr','ESS'})];
   rep=@(value)repmat(value,n,1);
   curves=[curves;table(rep(e),rep(m),rep(t),ts(keep)-p.kin(2),y,L,x,lo,hi,z,'VariableNames',{'event','model','target','time_s','measured','load','full','low','high','control'})];
  end
 end
end
assert(height(scores)==52);writetable(scores,fullfile(out,'scores.csv'));writetable(curves,fullfile(out,'curves.csv'));writetable(loads,fullfile(out,'loads.csv'));
[g,M,t]=findgroups(conv.pairs,conv.target);writetable(table(M,t,splitapply(@median,conv.covariance_fraction,g),splitapply(@median,conv.gain_fraction,g),'VariableNames',{'pairs','target','covariance','gain'}),fullfile(out,'covariance.csv'));
both=table;
for j=1:4
    for m=["Two","Four"]
        T=readtable(fullfile(out,ids(evalIdx(j))+"_"+m+"_convergence.csv"),'TextType','string');
        T.event=repmat("E"+j,height(T),1);
        T.model=repmat(m,height(T),1);both=[both;T]; %#ok<AGROW>
    end
end
writetable(both,fullfile(out,'covariance_by_model.csv'));
kw_tables(out);
end
