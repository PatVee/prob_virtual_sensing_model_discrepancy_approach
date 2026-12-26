function kw51_fullfield_bank(root,run,out)
% Full-field extension of select_sensors, rb_four and six-mode shape_banks.
kwmo_setup(fullfile(root,'data','model'));
back=pwd;guard=onCleanup(@()cd(back));cd(kw_fe_folder(fullfile(root,'data','model')));
official=load('sensor_definition.mat'); blue=load(fullfile(run,'blueprint_modal_bank.mat'));
[K,M,T,Nodes,Types,Sections,Materials,Elements,dof]=model_kw51(1,1,0,1,1,0,0,1,[]);
K=(K+K')/2;M=(M+M')/2;
ids=floor(Elements(:,5:6)/1000);
sel=(ids(:,1)==101|ids(:,1)==102)&ids(:,1)==ids(:,2)&Elements(:,2)~=3;
ele=Elements(sel,1:end-1); assert(all(ele(:,3)==1));
[ok,ind]=ismember(ele(:,5:6),Nodes(:,1));assert(all(ok(:))); ex=reshape(Nodes(ind,2),size(ind));assert(all(ex(:,2)>ex(:,1)));
sup=Nodes(ismember(Nodes(:,1),[1 2 3 4]),1:2);xL=sup(sup(:,1)==3,2); xB=sup(sup(:,1)==1,2);assert(xL>xB);
un=unique(ele(:,5:6)); sd=reshape(un+(1:6)/100,[],1); [L,I]=selectdof(dof,sd);
[forces,~]=elemforces(Nodes,ele,Types,Sections,Materials,dof,L');
n=size(ele,1);R=zeros(2*n,numel(dof));E=Materials(1,2);
gir=repmat(floor(ele(:,5)/1000)-100,2,1);x=ex(:);chain=xL-x;
for side=0:1
    k=side*6;rows=side*n+(1:n);
    R(rows,I)=1e6/E*(squeeze(forces(:,k+1,:))/Sections(1,2) ...
        -.1919*squeeze(forces(:,k+6,:))/Sections(1,7) ...
        -.150*(3-2*gir(rows)).*squeeze(forces(:,k+5,:))/Sections(1,6));
end
element=repmat(ele(:,1),2,1);face=[ones(n,1);2*ones(n,1)];
keep=x>=xB-1e-7 & x<=xL+1e-7;
R=R(keep,:);gir=gir(keep);chain=chain(keep);element=element(keep);face=face(keep);x=x(keep);
[ok,nameRow]=ismember(blue.labels(1:5),official.labels_s);assert(all(ok));
protected=zeros(5,1);sensorMapError=zeros(5,1);
for j=1:5
    r=official.Ss(nameRow(j),:)*1e6;[v,protected(j)]=min(vecnorm(R-r,2,2));sensorMapError(j)=v/norm(r);
end
assert(max(sensorMapError)<1e-9);
% The five annotated stations correspond to the verified section faces.
kw_geometry(root,fullfile(run,'figures'),Nodes,Elements, ...
    element(protected),face(protected),blue.labels);
R=sparse(R); orig=protected(1:3);
[K4,~,T4,~,~,~,~,~,d4]=kw4_model(1,1,0,1,1,2,0,1,[]);assert(isequal(dof,d4));K4=(K4+K4')/2;
[ok,bx]=ismember([101 201 301 401],round(dof(:)*100));assert(all(ok));
[Jall,~]=kwb_static_map(K4,T4,[R(protected,:);official.Sd*1e3;R],dof,bx);
J=Jall(8:end,:);J=J-mean(J,2);
adj=(K4\(T4'*R'))'*T4';grid=blue.xgrid(:);
H0=zeros(numel(grid),size(R,1),2);H2=H0;
for tr=1:2
    letter=char('A'+tr-1);p0=xrail_2_P(letter,grid,1,zeros(size(grid)));p30=xrail_2_P(letter,grid,1,30*ones(size(grid)));
    p2=(p30-p0)/900;H0(:,:,tr)=(adj*p0)';H2(:,:,tr)=(adj*p2)';
    F0{tr}=T'*p0;F2{tr}=T'*p2;
end
bearing=full(official.Sd*T);[~,piv]=max(abs(bearing),[],2);assert(numel(unique(piv))==2);
masks={[],1,2,[1 2]};state0=zeros([size(H0) 4]);state2=state0;
for j=1:4
    lock=masks{j};free=true(size(K,1),1);free(piv(lock))=false;z=speye(size(K,1));z=z(:,free);
    if ~isempty(lock),z(piv(lock),:)=-sparse(bearing(lock,piv(lock))\bearing(lock,free));end
    [u,w]=kwmo_solve_modes(z'*K*z,z'*M*z,50);u=z*u(:,1:6);w=w(1:6);
    op=full(R*T*u);omega=w(:);
    for tr=1:2
        p0=full(u'*F0{tr});p2=full(u'*F2{tr});
        state0(:,:,tr,j)=((op./omega'.^2)*p0)';state2(:,:,tr,j)=((op./omega'.^2)*p2)';
        if j==1, modal0(:,:,tr)=p0';modal2(:,:,tr)=p2';end
    end
    if j==1, phi=op;frequency=omega/(2*pi);end
end
% Reconstruct the four-passage development fit used for the placement study.
a=load(fullfile(run,'prepared.mat'),'ev','split','ids');
sel=find(ismember(a.ids,["traindata_20191210_170156","traindata_20191214_081217", ...
    "traindata_20191214_171253","traindata_20191215_081100"]));
assert(numel(sel)==4 && all(startsWith(a.split.role(sel),"D")));
cal=rb_learn(a.ev(sel)); span=xL-xB;
fprintf('Layout development scale %.8f (four earlier December passages).\n',cal.scale);
save(fullfile(out,'fullfield_bank.mat'),'H0','H2','J','state0','state2','modal0','modal2','phi','frequency','grid','chain','x','gir','orig','protected','face','element','span','xL','xB','cal','sensorMapError','-v7');
fprintf('Full field %d section faces, bearing span %.3f m, current chainages %.3f %.3f %.3f m, map error %.2g\n',numel(chain),span,chain(orig),max(sensorMapError));
end
