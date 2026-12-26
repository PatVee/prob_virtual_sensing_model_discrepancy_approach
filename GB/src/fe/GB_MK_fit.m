function T=GB_MK_fit(root,out)
% Shaker-only update of the Garather Bach reference model, R2023a.
% No passage data or validation scores are used by the calibration.
% Assemble from nominal dimensions. No saved FE matrices are inputs.
c=jsondecode(fileread(fullfile(root,'config','model.json')));
raw=bw_lorenzen_modes(bw_lorenzen_assemble(bw_lorenzen_mesh(c)));
raw.observation_maps=bw_lorenzen_observation_maps(raw);
[mass,up]=bw_shaker_physical_mass_update(raw,root);
cfg=jsondecode(fileread(fullfile(root,'config','physical_update.json')));
ens=bw_shaker_ensemble(fullfile(root,'shaker_informed'));
S=readtable(fullfile(root,'shaker_informed','data','stw_spatial_mode_shapes_2025.csv'),'TextType','string');
o1=double(S.mode1_STW(:));o2=double(S.mode2_STW(:));
target=[ens.baseline.f1_Hz ens.baseline.f2_Hz];
assert(height(S)==4 && height(ens.states)==84 && isequal(mass.fixed,raw.fixed));
pm=[up.residual_dynamic_participation up.outer_redistribution_fraction 1 1];
assert(norm(raw.K-mass.K,'fro')<1e-8*norm(raw.K,'fro'));
[~,U,O]=massParts(raw);
n=size(raw.K,1);zd=3:6:n;td=6*(raw.top(:)-1)+3;
Ud=spdiags(kron(U,[1 1 1 0 0 0]'),0,n,n);
Od=spdiags(kron(O,[1 1 1 0 0 0]'),0,n,n);
Ks=spdiags(raw.foundation,0,n,n);Kb=raw.K-Ks;
Mb=raw.M-Ud;
assert(norm(Mb+pm(1)*((1-pm(2))*Ud+pm(2)*Od)-mass.M,'fro')<1e-6*norm(mass.M,'fro'));
% Independent bounds on the steel stiffness multiplier and on the vertical
% upper-flange spring modulus. r = beta/alpha, K=alpha*(Ksteel+r*Kspring).
lo=[.4 0 .9 .1];hi=[1 .35 1.1 10];zl=log(lo(4)/hi(3));zu=log(hi(4)/lo(3));
assert(norm(cfg.residual_dynamic_participation_bounds(:)-[.4;1])<1e-12);
assert(norm(cfg.outer_redistribution_bounds(:)-[0;.35])<1e-12);
assert(cfg.objective_shape_weight==.02 && cfg.objective_frequency_log_weight==1);
% Exact four-station interpolation coordinates.
H=sparse(4,n);
for i=1:4
    g=1+strcmpi(S.girder(i),'B');x=raw.c.bearing_x_m(1)+S.x_FE_m(i);
    k=min(numel(raw.x)-1,find(raw.x<=x,1,'last'));v=(x-raw.x(k))/(raw.x(k+1)-raw.x(k));
    H(i,6*(raw.top(g,[k k+1])-1)+3)=[1-v v];
end
% Construct an enriched Rayleigh-Ritz search space using full FE snapshots.
% Only the two matched modes are needed at each additional snapshot.
basis=[raw.P(:,1:12),mass.P(:,1:12)];
seed=[1 0 .9 .1;1 0 1.1 10;.4 0 .9 .1;.4 .35 .9 .1;.4 0 1.1 10;.4 .35 1.1 10;1 .35 1 1];
for i=1:size(seed,1)
    fe=makeFE(seed(i,:),30); [~,~,ii]=actual(fe);
    basis=[basis fe.P(:,ii)]; %#ok<AGROW>
end
opts=optimset('Display','off','MaxIter',700,'MaxFunEvals',1100,'TolFun',1e-15,'TolX',1e-7);
trace=[]; fitgap=inf;
for it=1:5
    [Q,D,~]=svd(basis,'econ');Q=Q(:,diag(D)>D(1,1)*1e-9);
    red=@(A) Q'*(A*Q);
    Kr=red(Kb);Sr=red(Ks);Mr=red(Mb);Ur=red(Ud);Or=red(Od);
    Hg=H*Q; Zg=Q(zd,:);Tg=Q(td,:);
    % Profile out overall stiffness analytically for every spring ratio.
    % This leaves one scalar search for stiffness-only and three for joint.
    optK=@(z) loss([1 0 z]);
    zz=linspace(zl,zu,35);cost=arrayfun(optK,zz);
    [~,best]=min(cost);
    z=fminbnd(optK,zz(max(1,best-1)),zz(min(numel(zz),best+1)),opts);
    if cost(best)<optK(z),z=zz(best);end
    [jk,pk]=loss([1 0 z]);
    seeds=[pm(1:2) 0;.51 .08 -1.5;.64 .2 1.6;.67 .05 -.5;.52 .25 .7;.78 .22 2.1];
    jc=inf;
    for j=1:size(seeds,1)
        [z,~,exitflag]=fminsearch(@loss,seeds(j,:),opts);
        [obj,p]=loss(z); trace=[trace;it j exitflag p obj]; %#ok<AGROW>
        if obj<jc,jc=obj;pc=p;end
    end
    if it==1
        [~,rawfreq]=actual(raw); [~,massfreq]=actual(mass);
        fprintf('Pre-update %.7f %.7f, mass %.7f %.7f\n',rawfreq,massfreq);
    end
    fk=makeFE(pk,30);fc=makeFE(pc,30);
    [j1,h1,i1,mac1]=actual(fk);[j2,h2,i2,mac2]=actual(fc);
    [~,~,rh1,rm1]=loss([1 0 log(pk(4)/pk(3))]);
    [~,~,rh2,rm2]=loss([pc(1:2) log(pc(4)/pc(3))]);
    fitgap=max(abs([rh1-h1 rh2-h2 rm1-mac1 rm2-mac2]));
    fprintf('Search %d gap %.4g, stiffness %.9g vs %.9g, joint %.9g vs %.9g\n',it,fitgap,jk,j1,jc,j2);
    disp([pk;pc]);
    if it>=2 && fitgap<1e-6 && max(abs([pk pc]-prior))<1e-3,break;end
    prior=[pk pc];basis=[basis fk.P(:,i1) fc.P(:,i2)]; %#ok<AGROW>
end
assert(fitgap<1e-5,'Search needs more enrichment');
writetable(array2table(trace,'VariableNames',{'Iteration','Start','ExitFlag','Eta','Lambda','Alpha','Beta','ProjectedJ'}),fullfile(out,'Search.csv'));
names=["Original","Mass","Stiffness","Combined"];pars=[1 0 1 1; pm;pk;pc];T=table;
for i=1:4
    model=names(i);p=pars(i,:);
    if i==1,fe=raw;elseif i==2,fe=mass;else,fe=makeFE(p,raw.c.number_of_modes);end
    [obj,h,idx,mac]=actual(fe);
    if i>=3,ref=[j1 j2];assert(abs(obj-ref(i-2))<1e-7);end
    assert(max(fe.freq)>25 && max(fe.residual(idx))<1e-5);
    sel=unique([find(fe.freq<=25);idx(:)]);
    T=[T;table(model,p(1),p(2),p(3),p(4),idx(1),idx(2),h(1),h(2),mac(1),mac(2),obj,numel(sel),...
      max(fe.residual(idx)),target(1),target(2),'VariableNames',{'Model','Eta','Lambda','SteelFactor','SpringFactor','BendMode','TorsionMode','Bending_Hz','Torsion_Hz','MAC_B','MAC_T','Objective','Modes','MaxEigResidual','Shaker_B_Hz','Shaker_T_Hz'})]; %#ok<AGROW>
    save(fullfile(out,model+"_FE.mat"),'fe','idx','p','model','target','obj','mac','h','-v7');
    if model=="Combined",gb_static(raw,fe,p,out);end
end
disp(T);writetable(T,fullfile(out,'Shaker.csv'));
    function fe=makeFE(p,nm)
        fe=raw;
        fe.K=p(3)*Kb+p(4)*Ks;fe.foundation=p(4)*raw.foundation;
        fe.c.top_foundation_N_m3=p(4)*raw.c.top_foundation_N_m3;
        fe.c.E_Pa=p(3)*raw.c.E_Pa;
        fe.M=Mb+p(1)*((1-p(2))*Ud+p(2)*Od);
        fe.added_mass=raw.added_mass-U+p(1)*((1-p(2))*U+p(2)*O);
        fe.c.number_of_modes=nm;fe=bw_lorenzen_modes(fe);
        if nm>30
            fe.observation_maps=bw_lorenzen_observation_maps(fe);
            fe=rmfield(fe,intersect(fieldnames(fe),{'comparison','modal_table'}));
        end
    end
    function [val,h,idx,mac]=actual(fe)
        mm=mapModes(fe,S,o1,o2,cfg);
        idx=[mm.bending_index mm.torsion_index];h=reshape(fe.freq(idx),1,2);
        mac=[mm.bending_MAC mm.torsion_MAC];val=sum(log(h./target).^2+.02*(1-mac).^2);
    end
    function [val,p,fh,mc]=loss(v)
        et=min(1,max(.4,v(1)));la=min(.35,max(0,v(2)));ratio=exp(min(zu,max(zl,v(3))));
        ka=Kr+ratio*Sr;ma=Mr+et*((1-la)*Ur+la*Or);
        [Y,L]=eig((ka+ka')/2,(ma+ma')/2,'vector');fr=sqrt(real(L(:)))/(2*pi);
        ok=find(fr<=15/sqrt(.9));Y=Y(:,ok);fr=fr(ok);mp=Hg*Y;
        ratioTop=max(abs(Tg*Y),[],1)./max(max(abs(Zg*Y),[],1),eps);
        D1=abs(o1'*mp).^2./max((o1'*o1)*sum(mp.^2,1),eps);
        D2=abs(o2'*mp).^2./max((o2'*o2)*sum(mp.^2,1),eps);
        bad=ratioTop<cfg.minimum_top_line_participation;D1(bad)=-inf;D2(bad)=-inf;
        [b,ib]=max(D1);D2(ib)=-inf;[t,jt]=max(D2);
        mc=[b t];f0=[fr(ib) fr(jt)];
        al=min(min(1.1,10/ratio),max(max(.9,.1/ratio),exp(2*mean(log(target./f0)))));
        p=[et la al al*ratio];fh=f0*sqrt(al);
        val=sum(log(fh./target).^2+.02*(1-mc).^2);
        if any(fh>15)||~isfinite(val),val=100;end
    end
end

% Original project mass redistribution and mode matching.
function [walk,resU,resO]=massParts(fe)
nn=size(fe.nodes,1);walkArea=zeros(nn,1);c=fe.c;
for e=1:size(fe.beams,1)
    row=fe.beams(e,:);ids=row(1:2);p=fe.nodes(ids,:);
    if row(7)==2 && abs(p(2,1)-p(1,1))>1e-7
        le=norm(p(2,:)-p(1,:));walkArea(ids)=walkArea(ids)+le*c.walkway_width_m/2;
    end
end
walk=walkArea*c.walkway_surface_mass_kg_m2;
resU=double(fe.added_mass(:))-walk;
assert(min(resU)>-1e-7,'Residual nodal mass became negative.');resU=max(resU,0);
resO=zeros(nn,1);xu=unique(round(fe.nodes(:,1),9));
for ix=1:numel(xu)
    ids=find(abs(fe.nodes(:,1)-xu(ix))<5e-9);mx=sum(resU(ids));if mx<=0,continue;end
    edge=zeros(2,1);
    for g=1:2
        target=[xu(ix) c.girder_y_m(g) c.deck_z_m];
        [~,k]=min(sum((fe.nodes(ids,:)-target).^2,2));edge(g)=ids(k);
    end
    resO(edge)=resO(edge)+mx/2;
end
assert(abs(sum(resO)-sum(resU))<1e-6*max(sum(resU),1),'Outer redistribution does not conserve residual mass.');
end

function m=mapModes(fe,S,obs1,obs2,cfg)
nm=numel(fe.freq);mac1=-inf(nm,1);mac2=-inf(nm,1);topRatio=zeros(nm,1);
topDof=6*(double(fe.top(:))-1)+3;allZDof=(3:6:size(fe.P,1))';
for j=1:nm
    if fe.freq(j)>double(cfg.mode_mapping_max_frequency_Hz),continue;end
    pred=zeros(height(S),1);
    for k=1:height(S)
        g=1+strcmpi(char(S.girder(k)),'B');
        pred(k)=modeAtTop(fe,g,double(fe.c.bearing_x_m(1))+double(S.x_FE_m(k)),j);
    end
    mac1(j)=MAC(pred,obs1);mac2(j)=MAC(pred,obs2);
    topRatio(j)=max(abs(fe.P(topDof,j)))/max(max(abs(fe.P(allZDof,j))),eps);
end
valid=topRatio>=double(cfg.minimum_top_line_participation) & isfinite(mac1);
assert(any(valid),'No physically visible FE modes available for shaker mapping.');
a=mac1;a(~valid)=-inf;[bMAC,ib]=max(a);
a=mac2;a(~valid)=-inf;a(ib)=-inf;[tMAC,it]=max(a);
assert(isfinite(bMAC)&&isfinite(tMAC),'Could not map two distinct shaker modes.');
m=struct('bending_index',ib,'torsion_index',it,'bending_MAC',bMAC,'torsion_MAC',tMAC, ...
    'bending_top_ratio',topRatio(ib),'torsion_top_ratio',topRatio(it));
end

function v=modeAtTop(fe,g,x,j)
xn=double(fe.x(:));k=find(xn<=x,1,'last');if isempty(k),k=1;end;k=min(k,numel(xn)-1);
a=(x-xn(k))/max(xn(k+1)-xn(k),eps);ids=double(fe.top(g,[k k+1]));dof=6*(ids-1)+3;vv=double(fe.P(dof,j));v=(1-a)*vv(1)+a*vv(2);
end
function v=MAC(a,b),a=double(a(:));b=double(b(:));v=abs(a.'*b)^2/max((a.'*a)*(b.'*b),eps);end
