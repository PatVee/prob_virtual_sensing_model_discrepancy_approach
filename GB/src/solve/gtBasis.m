function [B,C,W]=gtBasis(F,p,allStates)
% Averaging and linear modal integration commute for each moving load.
sc=F.sc;v=p.speed_m_s;u=p.time_s(:);dt=sc.simulation_dt_s;
span=diff(F.bx);dur=(span+max(sc.axle_offsets_m))/v;
t=(-sc.pre_entry_s:dt:dur+sc.post_exit_s)';n=numel(t);m=size(F.P,2);
% Interpolate longitudinal bearing motion with five smoothed functions.
W=max(0,1-abs(5*t/dur-(1:5)));
j=t>dur;W(j,:)=0;W(j,end)=max(0,1-(t(j)-dur)/sc.post_exit_s);
[bf,af]=butter(4,2*dt*10,'low');
W=interp1(t,filtfilt(bf,af,W),u,'linear',0);
[x,~,ix]=unique(round(F.xy(:,1),10));[y,~,iy]=unique(round(F.xy(:,2),10));
[xl,xr]=edges(x);[yb,yt]=edges(y);a=F.bx(1);b=F.bx(2);
hx=[.6 1.2 2.4];hy=[.30 .45 .60];forces=zeros(n,m,8,3);
for k=1:3
    for rail=F.y0+[-1 1]*1.435/2
        dy=max(0,min(yt(iy),rail+hy(k))-max(yb(iy),rail-hy(k)));
        L=sparse(ix,1:numel(ix),dy,numel(x),numel(ix));
        A=L*F.P;area=full(sum(L,2));
        for j=1:numel(sc.axle_offsets_m)
            xp=a+v*t'-sc.axle_offsets_m(j); active=find(xp>=a-1e-12 & xp<=b+1e-12);
            d=max(0,min(xr,min(b,xp(active)+hx(k)))-max(xl,max(a,xp(active)-hx(k))));
            d=d./(area'*d);assert(all(abs(area'*d-1)<1e-9));
            i=ceil(j/2);forces(active,:,i,k)=forces(active,:,i,k)-.25*(d'*A);
        end
    end
end
% One common interpolation operator for the original linear interpolation.
r=interp1(t,(1:n)',u,'linear',NaN);g=find(isfinite(r));l=min(n-1,floor(r(g)));a=r(g)-l;
interpMat=sparse([g;g],[l;l+1],[1-a;a],numel(u),n);
% Low-pass the coordinates above Nyquist before sampling at 50 Hz.
extraMat=interpMat;
if F.aa
    Lf=400; bf=fir1(Lf,22.5/(0.5/dt),kaiser(Lf+1,7.86));
    h=Lf/2;pad=spdiags(repmat(bf,n,1),-h:h,n,n);
    extraMat=interpMat*pad;
end
H=zeros(numel(u),89,8,3);
for k=1:3,H(:,:,:,k)=response(forces(:,:,:,k),F,interpMat,extraMat,u,1);end
T=mean(H,4);B={T(:,1:7,:),T(:,8:48,:),T(:,49:89,:)};
C=[];if ~allStates,return;end
range={1:7,8:48,49:89};U=mean(forces,4);
dyn=cell(1,3);tr=dyn;comp=dyn;rec=dyn;
for k=1:3
    tr{k}=permute(H(:,range{k},:,:)-B{k},[4 1 2 3]);
    z=reshape(B{k},[1 size(B{k})]);
    comp{k}=(reshape([.8 1 1.2],[],1)-1).*z;
    rec{k}=(reshape([.92 1 1.08],[],1)-1).*z.*(k==1);
    dyn{k}=zeros(84,numel(u),numel(range{k}),8);
end
for j=1:84
    d=response(U,F,interpMat,extraMat,u,j+1)-T;
    for k=1:3,dyn{k}(j,:,:,:)=reshape(d(:,range{k},:),1,numel(u),[],8);end
end
wt=[.25;.50;.25];
C=struct('name',{'shaker_dynamic','load_transfer','common_compliance','strain_recovery'},...
    'delta_basis',{dyn,tr,comp,rec},'weights',{F.weight,ones(3,1)/3,wt,wt});
end
function Y=response(force,F,interpMat,extraMat,u,j)
% Newmark average acceleration with zero force before entry.
dt=F.sc.simulation_dt_s;h=4/dt^2;V=zeros(numel(u),size(force,2),8);
assert(all(force(1,:,:)==0,'all'));
for i=1:size(force,2)
    w=F.omega(i,j);d=4*F.zeta(i,j)*w/dt;
    X=filter([1 2 1],[h+d+w^2 2*(w^2-h) h-d+w^2],squeeze(force(:,i,:)));
    if F.aa && F.natHz(i)>25,V(:,i,:)=extraMat*X;else,V(:,i,:)=interpMat*X;end
end
Y=pagemtimes(V,F.G');
end
function [lo,hi]=edges(x)
m=(x(1:end-1)+x(2:end))/2;lo=[x(1);m];hi=[m;x(end)];
end
