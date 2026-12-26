function [dh,dd]=mode_block(B,S,groups,sc,zNom,E,kin,loads,mult,first,last,ppc,needSix)
% Precompute group unit-axle impulse responses, then apply the original loads.
t=E.time_s(:);nt=numel(t);na=size(loads,2);ns=size(loads,1);
dh=zeros(nt,7,na);dd=zeros(ns,nt,7);op=zeros(nt,7,na,9);
tr=1+strcmp(E.track,'B'); tau=E.rail_offsets_s(:)'; f6=B.frequency_Hz(1:6)';
if first<=6, fmax6=max([f6,max(S.frequency_ratio.*f6,[],1)]);end
for m=first:last
    f=B.frequency_Hz(m);phi=B.output_modes(:,m).*mult;
    if m<=6, maxf=fmax6; z0=S.median_damping(m);else,maxf=f*max([1;sc(:,2)]);z0=zNom;end
    h=min(median(diff(t))/4,1/(ppc*maxf));
    ts=min(t(1),kin(2)-max(5,abs(min(B.xgrid))/kin(1)+2));
    tt=linspace(ts,t(end),ceil((t(end)-ts)/h)+1)';h=tt(2)-tt(1);
    G=force_at(B,E,kin,tau,tr,m,tt);Gt=force_at(B,E,kin,tau,tr,m,t);
    du=tt(2)-tt(1); pos=max(0,min(numel(tt)-1,(t-tt(1))/du));k=min(floor(pos)+1,numel(tt)-1);a=pos-(k-1);
    Q=osc(G,f,z0,h);qn=(1-a).*Q(k,:)+a.*Q(k+1,:);
    unit=qn-Gt/(2*pi*f)^2;
    dh=dh+reshape(unit,nt,1,na).*reshape(phi,1,7,1);
    if m<=6 && needSix
        for start=1:16:ns
            ix=start:min(start+15,ns); F=G*loads(ix,:)'; yn=zeros(nt,numel(ix));
            for j=1:numel(ix)
                i=ix(j);q=osc(F(:,j),f*S.frequency_ratio(i,m),S.damping_ratio(i,m),h);
                yn(:,j)=(1-a).*q(k)+a.*q(k+1);
            end
            d=yn-qn*loads(ix,:)';dd(ix,:,:)=dd(ix,:,:)+reshape(d',numel(ix),nt,1).*reshape(phi,1,1,7);
        end
    elseif m>6
        for g=1:9
            q=osc(G,f*sc(g,2),sc(g,3),h); d=(1-a).*q(k,:)+a.*q(k+1,:)-qn;
            op(:,:,:,g)=op(:,:,:,g)+reshape(d,nt,1,na).*reshape(phi,1,7,1);
        end
    end
end
if last>6
    for g=1:9
        ix=groups==g;dd(ix,:,:)=dd(ix,:,:)+reshape(loads(ix,:)*reshape(op(:,:,:,g),nt*7,na)',nnz(ix),nt,7);
    end
end
end

function q=osc(force,f,z,h)
w=2*pi*f;b=4/h^2;c=4*z*w/h;k=w*w;
q=filter([1 2 1],[b+c+k 2*(k-b) b-c+k],force,[],1);
end

function F=force_at(B,E,kin,tau,tr,m,t)
d=t-kin(2);v=kin(1);acc=kin(4);vr=v+acc*(E.rail_first_time_s-kin(2));
x=v*d+.5*acc*d.^2-(vr*tau+.5*acc*tau.^2);if kin(3)<0,x=116.316-x;end
grid=B.xgrid(:);u=(x-grid(1))/(grid(2)-grid(1));ix=min(max(floor(u)+1,1),numel(grid)-1);
a=u-(ix-1);p=B.modal_force0(:,m,tr);s=B.modal_force2(:,m,tr);
F=1e5*((p(ix)+a.*(p(ix+1)-p(ix)))+(v+acc*d).^2.*(s(ix)+a.*(s(ix+1)-s(ix)))).*(x>=grid(1)&x<=grid(end));
end
