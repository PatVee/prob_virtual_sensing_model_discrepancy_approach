function [B,J]=rb_four(model,blue)
% Release all four longitudinal bearings and fix the arbitrary common translation.
root=kwmo_setup(model);old=pwd;clean=onCleanup(@()cd(old)); %#ok<NASGU>
cd(kw_fe_folder(root)); S=load('sensor_definition.mat');
[K,~,T,~,~,~,~,~,DOF]=kw4_model(1,1,0,1,1,2,0,1,[]);K=(K+K')/2;
[ok,ix]=ismember(blue.labels(1:5),S.labels_s);assert(all(ok));
R=[S.Ss(ix,:)*1e6;S.Sd*1e3];[ok,bx]=ismember([101 201 301 401],round(DOF(:)*100));assert(all(ok));
[J,~]=kwb_static_map(K,T,R,DOF,bx);J(1:5,:)=J(1:5,:)-mean(J(1:5,:),2);
J(6:7,:)=[0 0 1 0;0 0 0 1];adj=(K\(T'*R'))'*T';B=blue;x=blue.xgrid(:);
for tr=1:2
    letter=char('A'+tr-1);u=xrail_2_P(letter,x,1,zeros(size(x)));
    f=xrail_2_P(letter,x,1,30*ones(size(x)));
    B.H0(:,:,tr)=(adj*u)';B.H2(:,:,tr)=(adj*((f-u)/900))';
end
end
