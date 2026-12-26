function kw_sens_dynamics(root,g,here)
% Refit the quasi-static control and dynamic predictions for each mode count.
rows=1:4; levels=[6 12 25 50 100];peaks=true;
o=fullfile(here,'dynamic');if ~isfolder(o),mkdir(o);end
a=load(fullfile(g,'prepared.mat'),'model','P','ev','dm','evalIdx');
v=load(fullfile(here,'inputs','calibration.mat'));cal=v.c;dc=v.dc;
B=a.model.bank;S=a.model.samples;cfg=a.model.config;
assert(numel(B.frequency_Hz)==50&&isequal(S.fe_modes(:)',1:6));
ext=kwmo_build_modal_bank(fullfile(root,'data','model'),fullfile(o,'bank100.mat'),100);
assert(max(abs(ext.frequency_Hz(1:50)./B.frequency_Hz(1:50)-1))<1e-5);
B.frequency_Hz=[B.frequency_Hz(:);ext.frequency_Hz(51:end)];
for key={'output_modes','modal_force0','modal_force2'}
 k=key{1}; B.(k)=cat(2,B.(k),ext.(k)(:,51:end,:));
end
fr=median(S.frequency_ratio,2);z=median(S.damping_ratio,2);
groups=1+double(fr>quantile(fr,1/3))+double(fr>quantile(fr,2/3))+ ...
    3*(double(z>quantile(z,1/3))+double(z>quantile(z,2/3)));
sc=zeros(9,3);
for group=1:9
 use=groups==group;sc(group,:)=[sum(use),median(fr(use)),median(z(use))];
end
assert(all(sc(:,1)>0));zNom=median(z);
names={'sgBD1718C','sgBD2324C','dABLA','dABLC'};
for j=rows
 tic;role="E"+j;idx=a.evalIdx(j);p=a.P{idx};id=string(p.id);stem=fullfile(o,role);
 assert(p.isEval && isempty(p.disp));fprintf('Starting %s %s\n',role,id);
 e=a.ev{idx};datum=a.dm{idx};mult=[repmat(cal.scale,1,5) 1 1]';H=cat(3,e.H,e.Z).*reshape(mult,1,7,1);
 aux=struct;aux.datum_design=dc.gain*datum.h;aux.datum_cov=datum.cov;aux.datum_noise=dc.(['rms_' p.track]);
 aux.mean=zeros(length(p.t),7);aux.mean(:,6)=dc.gain*datum.center;
 E=struct('time_s',p.t(:),'track',p.track,'rail_offsets_s',p.at(:)-p.at(1),'rail_first_time_s',p.at(1),'event_id',p.id);
 D=load(fullfile(g,id+"_Four_design.mat"));nq=size(D.paired_bogies,2);
 loads=repelem(D.paired_bogies,1,2);
 assert(isequal(S.sample_ids(:),D.modal_ids(:)));
 baseRec=load(fullfile(g,id+"_Four_predictions.mat"),'M916');base=baseRec.M916;
 m=load(fullfile(g,id+"_validation.mat"),'validation_cutoff_Hz');
 clk=struct;clk.labels=names;clk.validation_cutoff_Hz=m.validation_cutoff_Hz;
 for ch=1:4,clk.native_time{ch}=base.(names{ch}).t(:);end
 if peaks && ~isfile(stem+"_peaks.csv")
    T=compareEvent(o,"rail_bearing",E,p.kin,B,S,cfg,H(:,:,1:nq),D.paired_bogies,loads,mult',kw51_active_mask(E,p.kin));
    writetable(T,stem+"_peaks.csv");
 end
 L=load(fullfile(here,'inputs',role+".mat"),'delta','id');assert(id==L.id);delta=L.delta;clear L
 [hist,C,est,check]=dynamic_rail_score(delta,H,p,cal,aux,base,clk,true);
 writetable(check,stem+"_check.csv");
 histClock=clk.native_time;
 save(stem+"_N0.mat",'hist','est','histClock','role','id');
 fprintf('%s control passed at %.1fs\n',role,toc);clear C
 activeH=zeros(size(H,1),7,size(loads,2));prevC={};prevHist={};first=1;
 for N=levels
    [dh,dd]=mode_block(B,S,groups,sc,zNom,E,p.kin,loads,mult,first,N,cfg.points_per_cycle,false);
    first=N+1;activeH=activeH+dh;delta=delta+dd;clear dh dd
    X=H;X(:,:,1:nq)=X(:,:,1:nq)+activeH(:,:,1:2:end)+activeH(:,:,2:2:end);
    [hist,C,est]=dynamic_rail_score(delta,X,p,cal,aux,base,clk,false);
    change=nan(4,1);
    if ~isempty(prevC)
       for ch=1:4,change(ch)=100*norm(C{ch}-prevC{ch},'fro')/norm(prevC{ch},'fro');end
    end
    save(stem+"_N"+N+".mat",'hist','histClock','est','change','role','id','sc','zNom');
    prevC=C;fprintf('%s completed N=%d in %.2fs\n',role,N,toc);
 end
 clear delta prevC C
end
end
