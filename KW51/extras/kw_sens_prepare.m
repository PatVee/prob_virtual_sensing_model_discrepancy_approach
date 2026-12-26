function kw_sens_prepare(g,here)
% Verify the development fit and build 916 modal differences per passage.
rows=1:4;
input=fullfile(here,'inputs');if ~isfolder(input),mkdir(input);end
S=load(fullfile(g,'prepared.mat'),'P','ev','dm','model','dev','evalIdx','split','c','dc','ids');
assert(isequal(string(S.split.role(S.dev)),("D"+(1:16))'));
assert(isequal(string(S.split.role(S.evalIdx)),("E"+(1:4))'));
assert(all(cellfun(@(p) p.isEval && isempty(p.disp),S.P(S.evalIdx))));
assert(all(cellfun(@(p) ~p.isEval,S.P(S.dev))));
assert(~any(ismember(S.dev,S.evalIdx)) && numel(S.model.samples.sample_ids)==916);
c=rb_learn(S.ev(S.dev));dc=rb_datum_learn(S.dm(S.dev),S.P(S.dev));
assert(isequal(string(c.dev(:)),S.ids(S.dev)) && abs(c.scale-S.c.scale)<1e-8);
assert(max(abs(c.C(:)-S.c.C(:)))<1e-7 && abs(dc.gain-S.dc.gain)<1e-7);
split=S.split;
save(fullfile(input,'calibration.mat'),'c','dc','split');
disp(split(:,1:3));fprintf('Calibration reproduced. Scale %.10g, gain %.10g\n',c.scale,dc.gain)
for j=rows
  i=S.evalIdx(j); p=S.P{i}; id=string(p.id);role="E"+j; tic
  dest=fullfile(input,role+".mat");
  if isfile(dest),continue;end
  d=load(fullfile(g,id+"_Four_design.mat"));
  assert(isequal(S.model.samples.sample_ids(:),d.modal_ids(:)));
  E=struct('time_s',p.t(:),'track',p.track,'rail_offsets_s',p.at(:)-p.at(1),'rail_first_time_s',p.at(1));
  [delta,record]=kwmo_modal_delta(S.model.bank,E,struct('kinematics',p.kin),S.model.config,repelem(d.paired_bogies,1,2),S.model.samples,...
          'PointsPerCycle',S.model.config.points_per_cycle,'SampleIndices',(1:916)');
  delta=delta.*reshape([repmat(c.scale,1,5),1,1],1,1,7);
  assert(all(isfinite(delta),'all'));
  tmp=fullfile(input,role+"_building.mat");
  save(tmp,'delta','role','id','record','-v7.3','-nocompression');movefile(tmp,dest);clear delta
  fprintf('Saved %s %s 916 pairs after %.2fs\n',role,id,toc);
end
end
