function g20_prepare(root,cfg,samples)
%G20_PREPARE Screen train archives, assign roles, and develop the bearing priors.
out=fullfile(root,'results');
archives=fullfile(root,'data');
md=fullfile(archives,'model');
stage=tempname;mkdir(stage);clean=onCleanup(@()rmdir(stage,'s')); %#ok<NASGU>
catalog=kw51bearingio.catalog(archives,stage,{});
assert(numel(catalog)==86,'KW51:ArchiveCount','Expected 86 December and January train records.');
inputs=kw51_prepare(catalog,out,true);
assert(numel(inputs)==56,'KW51:Screen','Expected 56 passages after the signal checks.');
gate=table(string({inputs.event_id})',string({inputs.status})', ...
    'VariableNames',{'event','exclusion_reason'});
writetable(gate,fullfile(out,'geometry_audit.csv'));
inputs=inputs(arrayfun(@(x)isempty(x.status),inputs));ids=string({inputs.event_id})';
split=kw_split(inputs);
writetable(split,fullfile(out,'split.csv'));
evalIdx=find(startsWith(split.role,"E"))';dev=find(startsWith(split.role,"D"))';
fprintf('Rebuilding intact and released-support FE operators.\n');
bank=kwmo_build_modal_bank(md,fullfile(out,'blueprint_modal_bank.mat'),50);
fields={'H0','H2','G','compliance_m_per_N','parameter','xgrid','labels', ...
    'boundary_description','support_force_names','common_translation_removed', ...
    'blueprint_fixed','leuven_kxx_N_m'};
blue=rmfield(bank,setdiff(fieldnames(bank),fields));
blue.xgrid=reshape(blue.xgrid,1,[]);
kwpe_save_mat(fullfile(out,'model_15.mat'),blue);
[four,J]=rb_four(md,blue);
modes=shape_banks(md,[6 50],blue);
h0=modes.grid0(:,:,:,:,1);h2=modes.grid2(:,:,:,:,1);
cfg.development_events=cellstr(ids(dev));
model=struct('bank',bank,'samples',samples,'config',cfg);
J2=lift2(md,blue);
save(fullfile(out,'operators.mat'),'blue','four','J','h0','h2','J2','model','-v7.3');
P=cell(1,20);ev=P;tw=P;dm=P;A=P;F=P;
for i=1:numel(inputs)
 u=inputs(i);isEval=ismember(i,evalIdx);
 [E,F{i}]=rail_alignment(blue,u.E,u.G);A{i}=E;
 assert(strcmp(E.track,split.track(i))&&numel(u.G.times)==split.axles(i)&&isempty(u.G.details.inferred_axle_indices));
 assert(numel(u.G.peaks)==split.peaks(i));split.rms_m(i)=u.G.details.geometry_rmse_m;split.max_m(i)=u.G.details.geometry_max_error_m;
 p=struct('id',E.event_id,'track',E.track,'t',E.time_s(:),'ref',E.y_ref, ...
        'start',E.strain_start_sdn,'at',u.G.times(:),'kin',F{i}.kinematics,'isEval',isEval, ...
        'raw','','oldOffsets',u.E.rail_offsets_s,'disp',[],'scoreKin',[]);
 if isEval
   old=kw51_fit(blue,u.E,1:3,0);p.scoreKin=old.kinematics;
 else
        % Only development bearing readings are exposed for coefficient learning.
        raw=load(u.raw_file,'predat_d'); d=raw.predat_d;
        [ok,j]=ismember({'dABLA','dABLC'},cellstr(d.labels));assert(all(ok));
        td=kw51_native_clock(d,p.start);
        dd=double(d.tdata(:,j))*1000; pre=td>=0 & td<1;
        assert(any(pre),'Missing displacement baseline.');
        for c=1:2
            if all(isfinite(dd(:,c)))
                dd(:,c)=kw51_filter(dd(:,c),min(.8,.4*double(d.fs)),double(d.fs));
                dd(:,c)=dd(:,c)-median(dd(pre,c));
            else
                dd(:,c)=NaN;
            end
        end
        p.disp=interp1(td,dd,p.t,'linear',NaN);
    end

 P{i}=p;ev{i}=rb_design(p,four,J,h0,h2);tw{i}=g20_twodesign(p,blue,J2,h0,h2);eb=ev{i};eb.H=tw{i}.H;dm{i}=rb_datum(eb);
end
assert(all(cellfun(@(p)isempty(p.disp),P(evalIdx))));
c=rb_learn(ev(dev));dc=rb_datum_learn(dm(dev),P(dev));c2=g20_twolearn(tw(dev));
early=dev(dev<evalIdx(1));assert(isequal(early,1:5));ce=rb_learn(ev(early));de=rb_datum_learn(dm(early),P(early));
assert(isequal(string(c.dev(:)),ids(dev)) && isequal(string(c2.dev(:)),ids(dev)) && isequal(string(ce.dev(:)),ids(early)));
assert(isequal(size(c.coeff),[23 16]) && isequal(size(c2.coeff),[13 16]));
writetable(split,fullfile(out,'matched.csv'));disp(split);
for q={c,c2,ce},fprintf('N=%d coeff=%d scale=%.10f reference noise=%s\n',numel(q{1}.dev),size(q{1}.coeff,1),q{1}.scale,mat2str(q{1}.noise,10));end
disp(dc);disp(de);
writetable(table([2;4],[c2.scale;c.scale],[size(c2.coeff,1);size(c.coeff,1)], ...
    'VariableNames',{'Bearings','StrainScale','CoefficientCount'}), ...
    fullfile(out,'development.csv'));
save(fullfile(out,'prepared.mat'),'archives','model','ev','dm','tw','A','F','ids','dev','early','evalIdx','c','dc','ce','de','c2','P','split','-v7.3');
end
function J=lift2(model,blue)
kwmo_setup(model);
previous=pwd;guard=onCleanup(@()cd(previous));cd(kw_fe_folder(model));
S=load('sensor_definition.mat'); [ok,ix]=ismember(blue.labels(1:5),S.labels_s);assert(all(ok));
R=[S.Ss(ix,:)*1e6;S.Sd*1e3];
[K,~,T,~,~,~,~,~,dof]=model_kw51(1,1,0,1,1,0,0,1,[]);
[J,audit]=g20_lift((K+K')/2,T,R,dof);cd(previous);
assert(norm(J(6:7,:)-eye(2),'fro')<1e-9);

end
