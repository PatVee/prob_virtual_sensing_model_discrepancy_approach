function gb_develop(cfg,nb,out,model)
% Train a distinct scale and bearing prior for each mode truncation.
% Bearings are always enumerated as near BA, near BB, far BA, far BB.
% The optional mass calibration writes inside the sensitivity folder.
report=fullfile(cfg.results,sprintf('GB23_Development%d.csv',nb));
if nargin<4
    model="Combined";
else
    assert(model=="Mass" && nb==3);
    report=fullfile(out,'MassDevelopment.csv');
end
loadData=load(fullfile(cfg.results,model+"_FE.mat"),'fe','p');
fe=loadData.fe;
ens=bw_shaker_ensemble(fullfile(cfg.root,'shaker_informed'));
G.c=cfg.c; G.sc=cfg.sc; G.ref=reshape(G.c.reference_model_indices,1,[]);
G.dev=cfg.dev;G.ev=cfg.ev;G.weight=ens.states.weight;
G.trainN=1000*gb_weights(cfg.A,2022);
G.parameters=loadData.p;
G.bx=reshape(fe.c.bearing_x_m,1,[]); G.y0=mean(fe.c.girder_y_m);
S=bw_four_bearing_basis(fe,1,G.ref);
G.positions=S.positions_FE_m;
ux=S.ux_dofs;
O=fe.observation_maps;G.x=O.x_dataset_m(:);
if nb==2
    % Two slides, with near BB now held as well as near BA.
    fe.fixed=union(fe.fixed,ux(2));
    fe.free=setdiff((1:size(fe.K,1))',fe.fixed);
    fe=bw_lorenzen_modes(fe);
    G.V=eye(2);G.null=[];
    lifts=zeros(size(fe.K,1),2);
    lifts(ux(3:4),:)=eye(2);
    internal=setdiff(fe.free,ux);
    lifts(internal,:)=-fe.K(internal,internal)\fe.K(internal,ux(3:4));
else
    % Three slides. Re-express balanced lifts relative to near BA.
    lifts=S.constraint_modes*S.Q(2:4,:)';
    lifts(1:6:end,:)=lifts(1:6:end,:)-lifts(ux(1),:);
end
G.fixed=fe.fixed;G.free=~ismember(ux,fe.fixed);
assert(nnz(G.free)==nb && norm(lifts(ux(G.free),:)-eye(nb),'fro')<1e-7);
Z0=[1e3*O.strain*lifts;O.displacement*lifts];
G.model=nb;ids=unique(fe.shells(fe.shells(:,6)==4,1:4));
G.xy=fe.nodes(ids,1:2);
[ii,mac]=identifyFamilies(fe,cfg.root);
G.sc.bending_mode_fe_index=ii(1);G.sc.torsion_mode_fe_index=ii(2);
fprintf('%d slides. Bending/torsion indices %d, %d (MAC %.5f, %.5f).\n',...
    nb,ii(1),ii(2),mac(1),mac(2));
assert(min(mac)>.9 && max(fe.residual(1:max(cfg.counts)))<1e-5);
for h=1:85
    if h==1,sh=ens.baseline;else,sh=table2struct(ens.states(h-1,:));end
    state=bw_stabil_modal_state(fe,sh,G.sc);
    G.omega(:,h)=state.omega_rad_s(1:max(cfg.counts));
    G.zeta(:,h)=state.zeta(1:max(cfg.counts));
end
T=table();
for m=cfg.counts
    F=G;F.modeIndices=(1:m)'; F.natHz=fe.freq(1:m);
    V=fe.P(:,1:m); F.P=V(6*(ids-1)+3,:);
    F.G=[1e6*(O.strain*V);1e3*(O.displacement*V)];
    F.omega=G.omega(1:m,:);F.zeta=G.zeta(1:m,:);
    F.aa=any(F.natHz>25);F.tag=m;
    W=cell(12,1);D=W;Y=W;sc=zeros(12,1);err=sc;
    for h=1:12
        p=bw4_input(cfg.results,F.dev(h));[B,~,W{h}]=gtBasis(F,p,false);
        D{h}=reshape(B{1}(:,F.ref,:),[],8)*F.trainN;
        Y{h}=p.reference_strain_microstrain(:);
        sc(h)=D{h}'*Y{h}/(D{h}'*D{h});
    end
    F.scale=median(sc);F.devScale=sc;
    F.G(1:7,:)=F.scale*F.G(1:7,:);
    F.Z3=Z0;F.Z3(1:7,:)=F.scale*F.Z3(1:7,:);
    if nb==3
        % Only two directions can be identified by the two references.
        [~,~,v]=svd(F.Z3(F.ref,:)); F.V=v(:,1:2);F.null=v(:,3);
    end
    F.Z=F.Z3*F.V;F.A22=zeros(10,12);
    for h=1:12
        Z=kron(F.Z(F.ref,:),W{h});res=Y{h}-F.scale*D{h};
        assert(rank(Z)==10);F.A22(:,h)=Z\res;
        err(h)=sqrt(mean((res-Z*F.A22(:,h)).^2));
    end
    F.mu=mean(F.A22,2);
    F.va=max(eps,repelem(mean(reshape(var(F.A22,0,2),5,2),1)',5));
    F.Q0=diag(F.va)\eye(10);F.Q0=(F.Q0+F.Q0')/2;
    T=[T;table(m,F.scale,mean(err),F.natHz(end),ii(1),ii(2),mac(1),mac(2),...
        'VariableNames',{'Modes','Scale','MeanTrainRMSE','LastHz','BendingIndex',...
        'TorsionIndex','BendingMAC','TorsionMAC'})]; %#ok<AGROW>
    save(fullfile(out,sprintf('M%03d.mat',m)),'F','-v7');
    dest=fullfile(out,'predictions',sprintf('M%03d',m));
    if ~isfolder(dest),mkdir(dest);end
end
disp(T);writetable(T,report);
end
function [indices,mac]=identifyFamilies(fe,pkg)
% Reproduce the four-station MAC and top-line participation screen from the
% original shaker calibration. A changed BC can change the FE mode numbers.
cfg=jsondecode(fileread(fullfile(pkg,'config','physical_update.json')));
S=readtable(fullfile(pkg,'shaker_informed','data','stw_spatial_mode_shapes_2025.csv'),'TextType','string');
z=fe.P(3:6:end,:); top=fe.P(6*(fe.top(:)-1)+3,:);
part=max(abs(top),[],1)./max(max(abs(z),[],1),eps);
valid=fe.freq(:).'<=cfg.mode_mapping_max_frequency_Hz & part>=cfg.minimum_top_line_participation;
shape=zeros(height(S),size(fe.P,2));
for i=1:height(S)
    g=1+strcmpi(S.girder(i),'B'); x=fe.c.bearing_x_m(1)+S.x_FE_m(i);
    shape(i,:)=interp1(fe.x(:),fe.P(6*(fe.top(g,:)-1)+3,:),x);
end
obs=[S.mode1_STW,S.mode2_STW]; indices=zeros(2,1); mac=zeros(2,1);
for j=1:2
    u=obs(:,j); score=(u.'*shape).^2./max((u.'*u)*sum(shape.^2,1),eps);
    score(~valid)=-Inf; [mac(j),indices(j)]=max(score);
    assert(isfinite(mac(j)),'No visible FE family found.'); valid(indices(j))=false;
end
end
