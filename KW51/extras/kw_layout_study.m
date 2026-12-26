function kw_layout_study(root,g,out,searchAgain)
%KW_LAYOUT_STUDY Evaluate gauge layouts on independently sampled train runs.
% Positions are one-based indices of section faces in the FE recovery bank.
% The main analysis keeps the published locations fixed. kw_reselect also
% runs the original training search. No response traces are used as input.
B=load(fullfile(out,'fullfield_bank.mat'));
R=load(fullfile(out,'layout_responses','relative_output.mat'));
B=prepareBank(B,R);
S=load(fullfile(g,'prepared.mat'),'model');S=S.model.samples;
[~,order]=sort(string(S.sample_ids));
combined=fullfile(root,'extras','layout_draws.mat');
if isfile(combined)
    draws=load(combined); % Optional output from regenerate_draws.py
else
    draws=struct;
    for scenario=0:7
        piece=load(fullfile(root,'extras','layout',sprintf('scenario%d.mat',scenario)));
        fields=fieldnames(piece);
        for iField=1:numel(fields)
            name=fields{iField};
            assert(~isfield(draws,name),'Duplicate layout input %s.',name);
            draws.(name)=piece.(name);
        end
    end
    clear piece
end
idx=order(draws.permutation(:));
assert(numel(unique(idx))==916);
B.f=S.frequency_Hz(idx,:);B.f=B.f./median(B.f(1:600,:),1);
B.z=S.damping_ratio(idx,:);B.z0=median(B.z(1:600,:),1);
B.sigma=median(B.cal.noise(1:3));
B.L=chol(B.cal.C,'lower');
if searchAgain
    stats=cell(8,1);
    for j=0:7
        C=buildCase(B,draws,j,true);
        X=C.X(1:end-1,:,:);clear C
        G=gram(X)/size(X,2);
        [U,e]=eig(mean(G,3),'vector');U=U(:,e>max(e)*1e-12);
        G=pagemtimes(U',pagemtimes(G,U));
        A=gram(reshape(reshape(X(:,1:10:end,:),[],size(X,3))*U,size(X,1),[],size(U,2)));
        stats{j+1}=struct('tr',1+floor(j/4),'G',G,'A',A/B.sigma^2);
    end
    clear X G A
    layouts=kw_select_layouts(stats,B,out);
    clear stats
else
    layouts={[],B.orig(:)',74,[3 74],[6 71 137],[6 71 92 284], ...
        [1 5 68 77 139],[1 4 68 72 117 284]};
end
names=["no_gauges";"current_3";"selected_"+string((1:6)')];
sites=unique([layouts{:}]);
ns=numel(B.chain);
assert(ns==284 && numel(sites)<=24 && isequal(sort(B.orig(:))',[22 31 61]));
risk=zeros(ns+1,2,numel(layouts)); audit=table;
for j=0:7
    fprintf('KW51 | Evaluating layout scenario %d of 8.\n',j+1);
    C=buildCase(B,draws,j,false);
    [errors,series,ess]=assess(C,B,draws,j,sites,layouts);
    tr=C.tr;
    risk(:,tr,:)=risk(:,tr,:)+reshape(errors,ns+1,1,[])/4;
    if j==0 || j==7,examples{tr}=series;end %#ok<AGROW>
    audit=[audit;table(j,tr,C.n,C.v,C.acc,C.rank,C.ret,ess,'VariableNames',...
        {'scenario','track_index','bogies','speed','acceleration','rank','energy','minimum_ess'})]; %#ok<AGROW>
    clear C
end
writetable(audit,fullfile(out,'simulation_audit.csv'));
risk=sqrt(risk);section=(1:ns)';chainage=B.chain;
girder=repmat("A",ns,1);girder(B.gir==2)="C";
scores=table;pos=strings(numel(layouts),2);
for k=1:numel(layouts)
    layout=repmat(names(k),ns,1);
    for tr=1:2
        tracks=["A","B"]; track=repmat(tracks(tr),ns,1);
        rmse=risk(section,tr,k);
        scores=[scores;table(layout,track,section,girder,chainage,rmse)]; %#ok<AGROW>
        sel=layouts{k};x=sort(chainage(sel(B.gir(sel)==tr)));
        if ~isempty(x),pos(k,tr)=join(compose('%.4f',x),", ");end
    end
end
writetable(scores,fullfile(out,'section_errors.csv'));
J=squeeze(max(risk(section,:,:),[],1))';D=squeeze(risk(end,:,:))';
T=table(names,pos(:,1),pos(:,2),J(:,1),J(:,2),max(J,[],2),D(:,1),D(:,2),'VariableNames',...
    {'layout','girder_A_m','girder_C_m','track_A_ue','track_B_ue','test_J','relative_A_mm','relative_B_mm'});
writetable(T,fullfile(out,'layout_results.csv'));
writetable(T(2:end,1:5),fullfile(out,'Table1_layouts.csv'));
disp(T(2:end,1:5));
[~,wc]=max(max(risk(section,:,2),[],2));assert(B.gir(wc)==2);
fprintf('Highest installed-layout error on Girder C, %.4f m from Leuven.\n',B.chain(wc));
labels={'end_C','Leuven_C_minus_A'}; rows=[wc,ns+1];
for i=1:2
    ex=examples{i};
    for k=1:2
        data=[ex.t squeeze(ex.y(rows(k),:,:))];
        fn=sprintf('case_%d_%s.csv',7*(i-1),labels{k});
        writetable(array2table(data,'VariableNames',{'t','truth','current_3_mean',...
            'selected_3_mean','selected_6_mean'}),fullfile(out,'layout_responses',fn));
    end
end
end

function B=prepareBank(B,R)
% Exclude faces on elements that extend beyond the bearing lines.
[~,~,key]=unique(B.element);counts=accumarray(key,1);keep=counts(key)==2;
map=cumsum(keep);assert(all(keep(B.protected)));B.orig=map(B.orig);B.protected=map(B.protected);
for k={'chain','x','gir','face','element'}
    field=k{1};B.(field)=B.(field)(keep);
end
% Append the unscaled relative displacement as a final response channel.
s=B.cal.scale;
B.phi=[B.phi(keep,:)*s; R.relPhi];B.J=[B.J(keep,:)*s; R.relJ];
B.H0=cat(2,B.H0(:,keep,:)*s,R.relH0);B.H2=cat(2,B.H2(:,keep,:)*s,R.relH2);
B.state0=cat(2,B.state0(:,keep,:,:)*s,R.rel0);
B.state2=cat(2,B.state2(:,keep,:,:)*s,R.rel2);
B.norm=vecnorm(B.phi(1:end-1,:));B.frequency=B.frequency(:)';
end

function G=gram(X)
Y=permute(X,[2 3 1]);G=pagemtimes(Y,'transpose',Y,'none');
end

function C=buildCase(B,D,j,design)
tr=1+floor(j/4);n=6+6*mod(floor(j/2),2);
if design
    vs=[26 37];accs=[-.25 -.55];u=D.(sprintf('design%d',j));
else
    vs=[29 34];accs=[-.38 .12];u=D.(sprintf('train%d',j));
end
v=vs(1+mod(j,2));acc=accs(1+mod(j,2));
d=[0,2.3,18.6,20.9,26.1,28.4,44.7,47,52.2,54.5,70.8,73.1];
if n==12,d=[d d+79];end
len=116.316+d(end);T=2*len/(v+sqrt(v^2+2*acc*len));t=(0:ceil(T/.02)-1)'*.02;
nt=numel(t);ns=size(B.phi,1);
q0=repmat([263.4 233.2 189.3 189.3 233.2 263.4]/200,1,n/6);
[q,avg,sd]=loads(q0,u);
p=v*t+.5*acc*t.^2;x=p-d;if tr==2,x=116.316-x;end
speed2=(v+acc*t).^2;
H=bogie(B.H0(:,:,tr),B.H2(:,:,tr),x,speed2,B.grid);
Z=zeros(ns,nt,23);w=max(0,1-abs(5*min(1,max(0,p/len))-(1:5)))*n/6;
for b=1:4,Z(:,:,(b-1)*5+(1:5))=reshape(B.J(:,b),[],1,1).*reshape(w,1,nt,5);end
for k=2:4
    h=bogie(B.state0(:,:,tr,k)-B.state0(:,:,tr,1),B.state2(:,:,tr,k)-B.state2(:,:,tr,1),x,speed2,B.grid);
    Z(:,:,19+k)=reshape(reshape(h,[],n)*q0',ns,nt);
end
% Simulate the training and held-out state perturbations on one fine clock.
qn=(q-avg)./sd;
if ~design,q=[q;loads(q0,D.(sprintf('test%d',j)))];end
R=motion(B,q,t,v,acc,d,tr);
flat=reshape(R,[],size(q,1)); theta=[ones(600,1) qn];
reg=(theta\flat(:,1:600)')'; rest=flat(:,1:600)-reg*theta';
scaled=reshape(reshape(rest,nt,6,600).*B.norm,[],600)/sqrt(600);
[V,e]=eig(scaled'*scaled,'vector');[e,ord]=sort(max(0,e),'descend');
r=min(16,find(cumsum(e)>=.995*sum(e),1)); modes=rest*V(:,ord(1:r))/sqrt(600);
reg=reshape(reg,nt,6,n+1);
Xq=H.*reshape(sd,1,1,[])+project(B.phi,reg(:,:,2:end));
Xb=reshape(reshape(Z,[],23)*B.L,ns,nt,23);
X=cat(3,Xq,Xb,project(B.phi,reshape(modes,nt,6,r)));
C=struct('n',n,'tr',tr,'v',v,'acc',acc,'t',t,'X',X,'rank',r,'ret',sum(e(1:r))/sum(e));
if design,return;end
qtest=(q(601:end,:)-avg)./sd;
C.W=flat(:,601:end)-reshape(reg,[],n+1)*[ones(1,316);qtest'];
C.qs=qtest';C.sd=sd';C.avg=avg';C.nom=q0';
tracks={'A','B'};ix=strcmp(B.cal.tracks,tracks{tr});
mb=(mean(B.cal.coeff,2)+sum(B.cal.coeff(:,ix),2))/(1+sum(ix));
C.mean=reshape(reshape(H,[],n)*avg'+reshape(Z,[],23)*mb,ns,nt)+B.phi*reg(:,:,1)';
end

function [q,m,sd]=loads(x,u)
% Independent truncated axle means, in units of 100 kN.
a=(.6-x)/.5;b=(2.2-x)/.5;p=normcdf(a);w=normcdf(b)-p;
q=x+.5*norminv(p+u.*w);
if nargout>1
    r=(normpdf(a)-normpdf(b))./w;m=x+.5*r;
    sd=.5*sqrt(1+(a.*normpdf(a)-b.*normpdf(b))./w-r.^2);
end
end

function h=bogie(a,b,x,v2,grid)
% Use both axles of each bogie and zero the forcing outside the rail grid.
h=zeros(size(a,2),size(x,1),size(x,2)/2);
for j=1:size(h,3)
    y=zeros(size(x,1),size(a,2));
    for k=2*j-1:2*j
        p=(x(:,k)-grid(1))/(grid(2)-grid(1)); i=min(numel(grid)-1,max(1,floor(p)+1));
        w=p-i+1;valid=x(:,k)>=grid(1)&x(:,k)<=grid(end);
        y=y+valid.*(a(i,:)+w.*(a(i+1,:)-a(i,:))+v2.*(b(i,:)+w.*(b(i+1,:)-b(i,:))));
    end
    h(:,:,j)=1e5*y';
end
end

function R=motion(B,q,t,v,acc,d,tr)
% Discrete average-acceleration Newmark recurrence at 220 samples per cycle.
t0=min([-5 B.grid(1)/v-2 t(1)]);
h=1/(220*max([1.02*max(B.f(1:600,:).*B.frequency,[],'all'),B.frequency]));
tt=linspace(t0,t(end),ceil((t(end)-t0)/h)+1)';dt=tt(2)-tt(1);
x=v*tt+.5*acc*tt.^2-d;if tr==2,x=116.316-x;end
F=bogie(B.modal0(:,:,tr),B.modal2(:,:,tr),x,(v+acc*tt).^2,B.grid);
p=(t-tt(1))/dt;ii=min(numel(tt)-1,max(1,floor(p)+1));w=p-ii+1;
sample=@(y)(1-w).*y(ii,:)+w.*y(ii+1,:);
a=4/dt^2;
osc=@(x,f,z)filter([1 2 1],[a+4*z*(2*pi*f)/dt+(2*pi*f)^2, ...
    2*((2*pi*f)^2-a),a-4*z*(2*pi*f)/dt+(2*pi*f)^2],x,[],1);
N=size(q,1);R=zeros(numel(t),6,N);
for m=1:6
    f=B.frequency(m);Fm=reshape(F(m,:,:),numel(tt),[]);
    nominal=sample(osc(Fm,f,B.z0(m)));
    for first=1:32:N
        b=first:min(first+31,N);force=Fm*q(b,:)';res=zeros(size(force));
        for j=1:numel(b)
            res(:,j)=osc(force(:,j),f*B.f(b(j),m),B.z(b(j),m));
        end
        R(:,m,b)=reshape(sample(res)-nominal*q(b,:)',numel(t),1,[]);
    end
end
end

function Y=project(phi,U)
Y=reshape(phi*reshape(permute(U,[2 1 3]),size(phi,2),[]),size(phi,1),size(U,1),[]);
end

function [err,ex,minESS]=assess(C,B,D,j,sites,layouts)
X=C.X;n=C.n;N=316;nt=numel(C.t);ns=size(X,1);L=size(X,3);
ii=1:10:nt;theta=zeros(L,N);theta(1:n,:)=C.qs;
theta(n+(1:23),:)=D.(sprintf('coeff%d',j));W=C.W;
R=reshape(W,nt,6,N);P=B.phi;
xs=X(sites,ii,:);eps=D.(sprintf('noise%d',j));
y=reshape(reshape(xs,[],L)*theta,numel(sites),[],N)+project(P(sites,:),R(ii,:,:))+B.sigma*eps(1:numel(sites),:,:);
% Evaluate all section errors from sufficient statistics, avoiding the
% large section x time x passage cube at each layout.
Y=reshape(permute(R,[2 1 3]),6,[]); ps=sum((P*(Y*Y'/(nt*N))).*P,2);
G=reshape(gram(X),[],ns)'/nt;XF=reshape(X,ns,[]);
p0=ones(L,1); p0(1:n)=C.sd.^2/.25;mp=zeros(L,1);mp(1:n)=(C.nom-C.avg)./C.sd;
err=zeros(ns,numel(layouts)); minESS=Inf;
ex.t=C.t;ex.y=zeros(ns,nt,4);
ex.y(:,:,1)=C.mean+reshape(reshape(X,[],L)*theta(:,1),ns,nt)+P*R(:,:,1)';
for k=1:numel(layouts)
    [~,ix]=ismember(layouts{k},sites);
    if isempty(ix)
        est=zeros(L,N);
    else
        A=reshape(xs(ix,:,:),[],L);obs=reshape(y(ix,:,:),[],N);
        V=(diag(p0)+A'*A/B.sigma^2)\eye(L);
        mu=V*(p0.*mp+A'*obs/B.sigma^2);
        [qh,ess]=boundedMean(mu(1:n,:),V(1:n,1:n),(.6-C.avg)./C.sd,...
            (2.2-C.avg)./C.sd,D.(sprintf('points%d',n)));
        minESS=min(minESS,ess);
        est=mu+(V(1:n,1:n)\V(1:n,:))'*(qh-mu(1:n,:));
    end
    diff=est-theta;covar=diff*diff'/N;
    cross=reshape(W*diff'/N,nt,6,L);
    mse=G*covar(:)+ps;
    for m=1:6
        mse=mse-(2/nt)*P(:,m).*(XF*reshape(cross(:,m,:),[],1));
    end
    assert(all(isfinite(mse)) && min(mse)>-1e-7);
    err(:,k)=max(0,mse);
    col=find([2 5 8]==k);
    if ~isempty(col),ex.y(:,:,col+1)=C.mean+reshape(reshape(X,[],L)*est(:,1),ns,nt);end
end
end

function [est,ess]=boundedMean(mu,V,low,high,points)
% Sequential truncated-normal importance sampling with 512 Sobol points.
[n,N]=size(mu);L=chol((V+V')/2,'lower');est=zeros(size(mu));ess=inf;
for j=1:32:N
    ix=j:min(j+31,N);m=mu(:,ix)';z=zeros(numel(ix),size(points,1),n);
    weights=ones(numel(ix),size(points,1));
    for k=1:n
        center=m(:,k);
        if k>1,center=center+sum(z(:,:,1:k-1).*reshape(L(k,1:k-1),1,1,[]),3);end
        a=(low(k)-center)/L(k,k);b=(high(k)-center)/L(k,k);
        flip=a>0;tmp=a(flip);a(flip)=-b(flip);b(flip)=-tmp;
        lo=normcdf(a);pr=normcdf(b)-lo;
        u=max(1e-300,min(1-1e-15,lo+pr.*points(:,k)'));
        z(:,:,k)=norminv(u).*(1-2*flip);weights=weights.*pr;
    end
    assert(all(isfinite(weights),'all') && all(sum(weights,2)>0),'Degenerate bounded-load samples.');
    weights=weights./sum(weights,2);ess=min(ess,min(1./sum(weights.^2,2)));
    est(:,ix)=m'+L*reshape(sum(weights.*z,2),numel(ix),n)';
end
end
