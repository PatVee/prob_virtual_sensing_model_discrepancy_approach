function summary=gb_update_train_comparison(mode)
% GB_UPDATE_TRAIN_COMPARISON  Optional common-prior sensitivity (R1.7).
% Run after main_GB. All four models use the same mass-only strain scale,
% physical bearing directions and prior, with the original 25 Hz cutoff.
% mode = "prepare" stops before the 96 passage fits.
arguments
    mode (1,1) string {mustBeMember(mode,["all","prepare"])} = "all"
end
cfg=gb_run("check");
old=path; prev=rng;
cleanup=onCleanup(@()path(old)); %#ok<NASGU>
restore=onCleanup(@()rng(prev)); %#ok<NASGU>
addpath(genpath(cfg.src),'-begin');
rng(20261223,'twister');
assert(cfg.sc.dynamic_max_frequency_Hz==25 && numel(cfg.dev)==12 && numel(cfg.ev)==24);
needed=["Shaker.csv";fullfile("permitted_inputs",cfg.dev+".mat")];
if mode=="all"
    needed=[needed;"comparison.mat";"Weighing2025.mat";...
        fullfile("permitted_inputs",cfg.ev+".mat")];
end
assert(all(isfile(fullfile(cfg.results,needed))),'Run main_GB before the train comparison.');
T=gb_update_comparison();
out=fullfile(cfg.results,'update_comparison','trains');
if ~isfolder(out),mkdir(out);end
% Stage 1. Estimate development parameters only on the 2022 trains.
massFolder=fullfile(out,'Mass');
if ~isfolder(massFolder),mkdir(massFolder);end
cfg.counts=T.Modes(T.Model=="Mass");
gb_develop(cfg,3,massFolder,"Mass");
d=load(fullfile(massFolder,sprintf('M%03d.mat',cfg.counts)),'F');
base=d.F;
assert(base.model==3 && isequal(base.free(:)',logical([0 1 1 1])));
assert(~base.aa && numel(base.mu)==10 && all(base.va>0));
% Stage 2. Keep the 2022 prior and its basis fixed while the full FE
% matrices, support lifts and selected modal operators change.
ens=bw_shaker_ensemble(fullfile(cfg.root,'shaker_informed'));
summary=table;
for j=1:height(T)
    name=T.Model(j);folder=fullfile(out,name);
    data=load(fullfile(cfg.results,name+"_FE.mat"),'fe','idx','p');
    F=mapOperators(data,base,ens);
    assert(F.tag==T.Modes(j) && isequal(F.V,base.V) && isequal(F.va,base.va));
    if name=="Mass"
        assert(max(abs(F.Z-base.Z),[],'all')<1e-7 && ...
            max(abs(F.G-base.G),[],'all')<1e-7);
    end
    dest=fullfile(folder,'predictions',sprintf('M%03d',F.tag));
    if ~isfolder(dest),mkdir(dest);end
    save(fullfile(folder,sprintf('M%03d.mat',F.tag)),'F','-v7');
    summary=[summary;table(name,F.tag,max(F.natHz),F.scale,...
        'VariableNames',{'Model','Modes','Highest_Hz','StrainScale'})]; %#ok<AGROW>
end
writetable(summary,fullfile(out,'Development.csv'));
disp(summary);
if mode=="prepare",return,end
% Stage 3. Only the corrected three-bearing fit enters this sensitivity.
for j=1:height(T)
    dest=fullfile(out,T.Model(j));
    fprintf('Optional train sensitivity, %s.\n',T.Model(j));
    gtRun(cfg.results,dest,T.Modes(j),1:numel(cfg.ev),true);
end
% Stage 4. Open validation outcomes after every model has been fitted.
v=load(fullfile(cfg.results,'comparison.mat'),'A');
w=load(fullfile(cfg.results,'Weighing2025.mat'),'w');
records=table; loads=table;
summary.StrainRMSE_ue=zeros(height(T),1);
summary.ProfileRMSE_mm=summary.StrainRMSE_ue;
summary.BogieRMSE_kN=summary.StrainRMSE_ue;
for j=1:height(T)
    name=T.Model(j);folder=fullfile(out,name);
    [E,U]=score(folder,name,T.Modes(j),base,v.A,w.w);
    strain=strlength(E.Target)==4;
    assert(nnz(strain)==96 && nnz(E.Target=="BA")==20 && nnz(E.Target=="BB")==19);
    summary.StrainRMSE_ue(j)=mean(E.RMSE(strain));
    summary.ProfileRMSE_mm(j)=mean(E.RMSE(~strain));
    summary.BogieRMSE_kN(j)=mean(U.BogieRMSE_kN);
    records=[records;E];loads=[loads;U]; %#ok<AGROW>
end
writetable(summary,fullfile(out,'Summary.csv'));
writetable(records,fullfile(out,'Records.csv'));
writetable(loads,fullfile(out,'TrainLoads.csv'));
disp(summary);
end

function F=mapOperators(data,base,ens)
% Re-evaluate the mode mapping for every FE matrix. The shaker measurements
% anchor both matched families for every model, including the nominal one.
F=base;fe=data.fe;F.parameters=data.p;
F.sc.bending_mode_fe_index=data.idx(1);
F.sc.torsion_mode_fe_index=data.idx(2);
F.omega=[];F.zeta=[];
for i=1:85
    if i==1,sh=ens.baseline;else,sh=table2struct(ens.states(i-1,:));end
    state=bw_stabil_modal_state(fe,sh,F.sc);
    if i==1,sel=state.selected_modes;end
    assert(isequal(sel,state.selected_modes) && all(ismember(data.idx,sel)));
    F.omega(:,i)=state.omega_rad_s(sel);
    F.zeta(:,i)=state.zeta(sel);
end
F.tag=numel(sel);F.modeIndices=sel;F.natHz=fe.freq(sel);
assert(max(F.natHz)<=F.sc.dynamic_max_frequency_Hz && max(fe.freq)>F.sc.dynamic_max_frequency_Hz);
F.aa=false;
O=fe.observation_maps;ids=unique(fe.shells(fe.shells(:,6)==4,1:4));
assert(isequal(F.xy,fe.nodes(ids,1:2)) && isequal(F.x,O.x_dataset_m(:)));
V=fe.P(:,sel);F.P=V(6*(ids-1)+3,:);
F.G=[F.scale*1e6*(O.strain*V);1e3*(O.displacement*V)];
S=bw_four_bearing_basis(fe,F.scale,F.ref);ux=S.ux_dofs;
assert(isequal(F.free,~ismember(ux,fe.fixed)) && isequal(F.positions,S.positions_FE_m));
lifts=S.constraint_modes*S.Q(2:4,:)';
lifts(1:6:end,:)=lifts(1:6:end,:)-lifts(ux(1),:);
assert(norm(lifts(ux,:)-[zeros(1,3);eye(3)],'fro')<1e-7);
F.Z3=[F.scale*1e3*(O.strain*lifts);O.displacement*lifts];
F.Z=F.Z3*base.V;
assert(rank(F.Z(F.ref,:))==2);
end

function [E,U]=score(folder,name,count,F,A,w)
% The measured and predicted profiles each use their own near-midspan
% absolute peak on the common passage grid. Aggregate one RMSE per record.
ev=string({A.event});labels=string({A.target});
[x,order]=sort(F.x(:));tags=string(F.c.target_labels(:));
E=table;U=table;
for id=F.ev(:)'
    p=load(fullfile(folder,'predictions',sprintf('M%03d',count),id+".mat"),'P','t','id');
    fit=p.P{1};
    assert(p.id==id && fit.modalCorrection && fit.priorVariant==2);
    assert(fit.changes(end,4)<F.c.fixed_point_tolerance_kN);
    q=fit.load_mean_kN(:);rq=sqrt(mean((q-w(:)).^2));
    U=[U;table(name,id,sum(q),sum(w),rq,fit.level,fit.steps,...
        'VariableNames',{'Model','Event','Total_kN','Weighed_kN','BogieRMSE_kN','Level','Steps'})]; %#ok<AGROW>
    t=A(ev==id & labels==tags(1)).x(:);
    for j=find(ev==id)
        g=labels(j);y=A(j).meas(:); col=find(tags==g);
        if ~isempty(col)
            mu=interp1(p.t,fit.strain_mean(:,F.c.target_model_indices(col)),t);
        else
            assert(ismember(g,["BA","BB"]));
            pos=A(j).x(:);X=interp1(x,eye(numel(x)),pos);
            [~,mid]=min(abs(pos-mean(x))); response=fit.("disp_"+g+"_mean");
            pred=interp1(p.t,response(:,order),t)*X';
            [~,peak]=max(abs(pred(:,mid)));mu=pred(peak,:)';
        end
        assert(isequal(size(mu),size(y)) && all(isfinite([y;mu])));
        E=[E;table(name,id,g,sqrt(mean((mu-y).^2)),...
            'VariableNames',{'Model','Event','Target','RMSE'})]; %#ok<AGROW>
    end
end
end
