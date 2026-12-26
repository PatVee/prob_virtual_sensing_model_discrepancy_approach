function g20_predict(out,rows)
% Infer axle and bogie loads without opening the held-out response channels.

load(fullfile(out,'prepared.mat'),'archives','model','ev','dm','tw','A','F','ids','dev','early','evalIdx','c','dc','ce','de','c2','P','split');
stage=tempname;mkdir(stage);clean=onCleanup(@()rmdir(stage,'s'));
cat=kw51bearingio.catalog(archives,stage,cellstr(ids(evalIdx)));
for j=rows
 k=evalIdx(j);id=char(ids(k));assert(strcmp(cat(j).event_id,id) && isempty(P{k}.disp));tic
 e=ev{k};e.p.raw=cat(j).path;e2=tw{k};e2.p.raw=cat(j).path;
 g20_fit(model,out,{e},dm(k),c,dc,'_Four');
 g20_fit(model,out,{e2},dm(k),c2,[],'_Two');
 if j==1,assert(all(early<k));g20_fit(model,out,{e},dm(k),ce,de,'_Early');end
 fprintf('%s bearing predictions complete in %.1fs\n',id,toc);
 dest=fullfile(out,[id '_Blueprint.mat']);
   E=A{k};fit=F{k};fit.event_id=id;fit.track=E.track;
   D=kw51_pair_design(id,model,[],numel(E.rail_offsets_s));fit.seed=D.seed;cfg=model.config;
   idx=(1:cfg.paired_count)';H=kw916_basis(model.bank,E,E.time_s,fit.kinematics);
   delta=kwmo_modal_delta(model.bank,E,fit,cfg,D.paired_loads_100kN,model.samples,'PointsPerCycle',cfg.points_per_cycle,'SampleIndices',idx);
   [pred,paths,axles,diagnostics]=kw916_predict(delta,idx,H,E,fit,cfg);
   assert(diagnostics.passed);
   loadTerm=reshape(reshape(H,[],numel(axles.mean_kN))*axles.mean_kN(:)/100,[],7);
   save(dest,'pred','paths','axles','diagnostics','fit','loadTerm','-v7');
   disp(diagnostics);
 fprintf('%s complete in %.1fs\n',id,toc);
end
end
