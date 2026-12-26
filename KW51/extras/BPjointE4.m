function BPjointE4(ref,folder)
% Re-estimate axle loads and structural state jointly for the blueprint case.
% Separate construction, posterior sampling and validation for E1 to E4.
stage='all';which=1:4;
if ~isfolder(folder), mkdir(folder);end
rngSaved=rng; guard=onCleanup(@()rng(rngSaved)); %#ok<NASGU>
S=load(fullfile(ref,'prepared.mat'),'A','P','evalIdx','ids','dev','model','split','c');
assert(numel(S.dev)==16 && numel(S.evalIdx)==4 && isempty(intersect(S.dev,S.evalIdx)));
assert(isequal(string(S.c.dev(:)),S.ids(S.dev)) && isequal(string(S.model.config.development_events(:)),S.ids(S.dev)));
assert(all("E"+(1:4)'==S.split.role(S.evalIdx))); assert(S.model.config.paired_count==916);
if ismember(string(stage),["all","operators"])
 for j=which
  k=S.evalIdx(j);assert(S.P{k}.isEval && isempty(S.P{k}.disp)); id=S.ids(k);
  B=load(fullfile(ref,id+"_Blueprint.mat"),'fit','diagnostics','loadTerm','axles');
  assert(B.diagnostics.passed);fprintf('E%d %s\n',j,id);
  D=kw51_pair_design(char(id),S.model,[],numel(S.A{k}.rail_offsets_s));assert(D.seed==B.fit.seed);
  x=operators(S.model,S.A{k},B.fit,D.paired_loads_100kN);
  x.id=id;x.track=string(S.A{k}.track);x.seed=mod(double(B.fit.seed),2e9);
  x.check=max(abs(B.loadTerm-reshape(reshape(x.H,[],numel(B.axles.mean_kN))*B.axles.mean_kN(:)/100,[],7)),[],'all');assert(x.check<1e-9);
  tic; c=S.model.config; lo=c.load_bounds_kN(1)/100; hi=c.load_bounds_kN(2)/100;
  [x.Q,x.upper]=boundBox(x.K,x.b,lo,hi);
  [~,ord]=sort(x.upper,'descend');x.lower=-inf;
  for p=ord(1:3)'
   x.lower=max(x.lower,boundEvidence(x.K(:,:,p),x.b(:,p),x.Q(:,p),lo,hi,c.axle_relative_log_sd));
  end
  x.keep=find(x.upper>=x.lower-30-log(numel(x.upper)));
  fprintf('E%d: %d states after exact screening, upper gap %.4g, lower margin %.4g, screening %.2fs\n',j,numel(x.keep),x.upper(ord(1))-x.upper(ord(2)),max(x.upper)-x.lower,toc);
  assert(ismember(ord(1),x.keep));save(fullfile(folder,"E"+j+"_operators.mat"),'-struct','x','-v7');clear x;
 end
end
if ismember(string(stage),["all","joint"])
 for j=which
  x=load(fullfile(folder,"E"+j+"_operators.mat"));assert(x.id==S.ids(S.evalIdx(j)));
  joint=jointSample(x,S.model.config);
  fprintf('E%d: state %d, mass %.9g, rhat %.5f, min ESS %.0f\n',j,joint.best,joint.weight(joint.best),joint.rhat,min([joint.bulk joint.tail]));
  save(fullfile(folder,"E"+j+"_joint.mat"),'-struct','joint','-v7');clear joint x;
 end
end
if ismember(string(stage),["score","all"]),scoreRuns(folder,ref,S);end
end

function out=operators(model,E,fit,paired)
% Newmark average-acceleration transfer at every state on the original FE
% force grid, interpolated over empirical impulse samples by pivoted QR.
bank=model.bank;mod=model.samples;c=model.config;modes=mod.fe_modes; M=size(paired,1);
t=E.time_s(:);kin=fit.kinematics;H=kw916_basis(bank,E,t,kin);n=size(H,3);T=numel(t);reference=E.y_ref;
f0=reshape(bank.frequency_Hz(modes),1,[]);z0=mod.median_damping;
freq=f0.*mod.frequency_ratio;damp=mod.damping_ratio;phi=bank.output_modes(:,modes);
h=min(median(diff(t))/4,1/(c.points_per_cycle*max([freq(:);f0(:)])));
ts=min(t(1),kin(2)-max(5,abs(min(bank.xgrid))/kin(1)+2));
tt=linspace(ts,t(end),ceil((t(end)-ts)/h)+1)'; h=tt(2)-tt(1);
tau=E.rail_offsets_s(:)';d=tt-kin(2);vr=kin(1)+kin(4)*(E.rail_first_time_s-kin(2));
x=kin(1)*d+.5*kin(4)*d.^2-(vr*tau+.5*kin(4)*tau.^2);
if kin(3)<0,x=116.316-x;end
assert(all(x(1,:)<min(bank.xgrid)|x(1,:)>max(bank.xgrid)));
tr=1+strcmp(E.track,'B');v2=(kin(1)+kin(4)*d).^2;
fine=(t-tt(1))/h;ix=min(numel(tt)-1,max(1,1+floor(fine)));frac=fine-(ix-1);
stride=(1:c.likelihood_time_stride:T)';L=numel(stride);R=cell(1,numel(modes));C=R;U=R;
imp=zeros(numel(tt),1);imp(1)=1;step=max(1,floor(.045/h));
sample=1:step:numel(tt);audit=(max(1,floor(step/2))+1):step:numel(tt);
err=0;timer=tic;
for j=1:numel(modes)
 F=1e5*(interp1(bank.xgrid,bank.modal_force0(:,modes(j),tr),x,'linear',0)+v2.*interp1(bank.xgrid,bank.modal_force2(:,modes(j),tr),x,'linear',0));
 yn=filtered(F,f0(j),z0(j),h,ix,frac);
 [num,den]=coeff(f0(j),z0(j),h);nom=filter(num,den,imp);
 sk=zeros(numel(sample),M);ak=zeros(numel(audit),M);
 for m=1:M
  [num,den]=coeff(freq(m,j),damp(m,j),h);a=filter(num,den,imp)-nom;
  sk(:,m)=a(sample);ak(:,m)=a(audit);
 end
 [~,tri,p]=qr(sk,0);r=max(1,nnz(abs(diag(tri))>abs(tri(1,1))*1e-11));
 W=zeros(r,M);W(:,p)=tri(1:r,1:r)\tri(1:r,:);
 errors=vecnorm(ak(:,p(1:r))*W-ak)./max(vecnorm(ak),1e-20);
 [em,iw]=max(errors);err=max(err,em);Rj=zeros(T*n,r);
 for v=1:r
  m=p(v); y=filtered(F,freq(m,j),damp(m,j),h,ix,frac)-yn;Rj(:,v)=y(:);
 end
 for m=unique([1 M iw])
  y=filtered(F,freq(m,j),damp(m,j),h,ix,frac)-yn;
  err=max(err,norm(Rj*W(:,m)-y(:))/max(norm(y(:)),1e-20));
 end
 assert(err<1e-6,'Operator interpolation check failed: %.5g',err);
 R{j}=Rj; C{j}=W;tmp=reshape(Rj,T,n,r);U{j}=reshape(tmp(stride,:,:),L*n,r);
end
clear F x Rj sk ak tmp;
fprintf('Transfer audit %.3g, %.1fs\n',err,toc(timer));
% Reference equations evaluated in batches to limit peak RAM.
H0=reshape(H(stride,1:3,:),3*L,n);
delta=zeros(3*L,M);batch=48;
for aa=1:batch:M
 mm=aa:min(aa+batch-1,M);B=modalBlock(U,C,phi,mm,L,n,1:3);
 delta(:,mm)=reshape(pagemtimes(B,reshape(paired(mm,:)',n,1,[])),3*L,[]);
end
rr=c.reference_noise_sigma_microstrain^2+c.cov_ridge*max(mean(reshape(var(delta,1,2),L,3),2),1e-12)+1e-12;
w=repmat(sqrt(c.likelihood_power./rr),3,1);Y=reshape(reference(stride,:),[],1).*w;
K=zeros(n,n,M);b=zeros(n,M);
for aa=1:batch:M
 mm=aa:min(aa+batch-1,M);B=(modalBlock(U,C,phi,mm,L,n,1:3)+H0).*w;
 K(:,:,mm)=pagemtimes(B,'transpose',B,'none');
 b(:,mm)=reshape(pagemtimes(B,'transpose',Y,'none'),n,[]);
end
out=struct('K',K,'b',b,'H',H,'R',{R},'C',{C},'phi',phi,'operatorError',err,'rr',rr,'stateids',{mod.sample_ids(:)});
end
function B=modalBlock(R,C,phi,mm,L,n,channels)
B=zeros(L,numel(channels),n,numel(mm));
for j=1:numel(R)
 v=reshape(R{j}*C{j}(:,mm),L,1,n,[]); B=B+v.*reshape(phi(channels,j),1,[]);
end
B=reshape(B,L*numel(channels),n,[]);
end
function [num,den]=coeff(f,z,h)
w=2*pi*f;a=4/h^2;d=4*z*w/h;k=w*w;num=[1,2,1]/(a+d+k);den=[1,2*(k-a)/(a+d+k),(a-d+k)/(a+d+k)];
end
function y=filtered(F,f,z,h,ix,frac)
[num,den]=coeff(f,z,h);v=filter(num,den,F);y=v(ix,:)+frac.*(v(ix+1,:)-v(ix,:));
end
function [Q,upper]=boundBox(K,b,lo,hi)
% Bound each concave log likelihood by a supporting hyperplane.
[n,M]=size(b);Q=repmat((lo+hi)/2,n,M);R=b-reshape(pagemtimes(K,reshape(Q,n,1,M)),n,M);
for it=1:1600
 change=0;
 for j=1:n
  e=max(lo-Q(j,:),min(hi-Q(j,:),R(j,:)./reshape(K(j,j,:),1,M)));
  change=max(change,max(abs(e)));Q(j,:)=Q(j,:)+e;R=R-reshape(K(:,j,:),n,M).*e;
 end
 if change<1e-9,break;end
end
R=b-reshape(pagemtimes(K,reshape(Q,n,1,M)),n,M);
upper=(.5*sum((b+R).*Q,1)+sum(max(R.*(lo-Q),R.*(hi-Q)),1))';
end
function out=boundEvidence(K,b,q,lo,hi,sig)
% Lower-bound the integral using the mass of a clipped load rectangle.
g=b-K*q;peak=.5*(b+g)'*q;levels=linspace(lo,hi,1001)';l=levels(1:end-1);u=levels(2:end);
base=1./sqrt(diag(K));out=-inf;
for c=-4:.5:1
 a=max(lo,q-base*exp(c));z=min(hi,q+base*exp(c));r=max(q-a,z-q);
 ll=peak+sum(min(g.*(a-q),g.*(z-q)))-.5*r'*abs(K)*r;
 low=.5*erfc(-log(z'./u)/(sqrt(2)*sig));low(:,z>=hi)=1;
 high=.5*erfc(-log(a'./l)/(sqrt(2)*sig));high(:,a<=lo)=0;
 lm=sum(log(max(0,low-high)),2);mx=max(lm);if isfinite(mx),out=max(out,ll+mx+log(mean(exp(lm-mx))));end
end
end

function joint=jointSample(x,c)
% Equal empirical probability for each measured state. When a single
% candidate remains after the upper/lower evidence bounds, total mass
% discarded is at most exp(-30). Otherwise use replicated evidence SMC.
if isscalar(x.keep)
 pp=1; tv=0;particles=0; kept=x.keep;
else
 [kept,pp,tv,particles]=evidenceSMC(x,c);
end
M=size(x.b,2);weight=zeros(M,1);weight(kept)=pp;[~,best]=max(weight);
ns=c.posterior_draw_count; T=size(x.H,1);n=size(x.H,3);
rng(mod(x.seed+1999,2^32),'twister');u=rand(ns,1); paths=nan(ns,T,4,'single');
sel=sum(u>=cumsum(pp(:))',2)+1;assert(all(sel<=numel(kept)));
pred=zeros(T,7);rhat=1;bulk=inf;tail=inf;total=0;ds=cell(numel(kept),1);
qmean=zeros(n,1);
for j=1:numel(kept)
 m=kept(j);ks=mod(x.seed+999+m-1,2^32);
 for N=[8000 32000 128000]
  [samples,states,d]=kwcl_sample(x.K(:,:,m),x.b(:,m),c,ks,'Draws',N,'Warmup',max(4000,N/2));
  dt=kwcl_diagnostics(sum(states(:,1:n,:),2));
  if d.passed && dt.max_rhat<=1.01 && min(dt.min_tail_ess,dt.min_bulk_ess)>=400,break;end
 end
 assert(d.passed && dt.max_rhat<=1.01 && min(dt.min_tail_ess,dt.min_bulk_ess)>=400);
 rhat=max([rhat d.max_rhat dt.max_rhat]);bulk=min([bulk d.min_bulk_ess dt.min_bulk_ess]);tail=min([tail d.min_tail_ess dt.min_tail_ess]);
 q=reshape(permute(samples,[1 3 2]),[],n);total=total+size(q,1);ds{j}={d,dt};
 qbar=mean(q,1)';qmean=qmean+pp(j)*qbar;
 Hm=reshape(x.H,T*7,n)+modalBlock(x.R,x.C,x.phi,m,T,n,1:7);
 pred=pred+pp(j)*reshape(Hm*qbar,T,7);
 pick=find(sel==j);Q=q(randi(size(q,1),numel(pick),1),:);
 if ~isempty(pick)
  tmp=reshape(Hm*Q',T,7,[]);
  paths(pick,:,:)=single(permute(tmp(:,4:7,:),[3 1 2]));
 end
end
noise=[c.target_noise_sigma_microstrain c.target_noise_sigma_microstrain c.displacement_noise_sigma_mm c.displacement_noise_sigma_mm];
paths=paths+single(randn(size(paths)).*reshape(noise,1,1,4));assert(all(isfinite(paths),'all'));
joint=struct('pred',pred,'paths',paths,'weight',weight,'best',best,'stateids',{x.stateids},'rhat',rhat,'bulk',bulk,'tail',tail,'draws',total,'details',{ds},'modal_tv',tv,'particles',particles,'id',x.id,'q_kN',qmean*100,'operatorError',x.operatorError);
end

function [kept,pp,tv,N]=evidenceSMC(x,c)
% A scaled, replicated adaptive-tempering sampler for candidates for which
% the deterministic bounds alone do not separate their marginal likelihoods.
% Same ESS ratio and convergence criterion as the earlier comparison.
ids=x.keep(:);nstate=numel(ids);
lo=c.load_bounds_kN(1)/100;hi=c.load_bounds_kN(2)/100;sig=c.axle_relative_log_sd;
for N=[192 768 3072 8192]
 Z=zeros(4,nstate);
 for rep=1:4
  for j=1:nstate
   m=ids(j);rng(mod(x.seed+73*(m-1)+431*(rep-1),2^32),'twister');
   Z(rep,j)=smcOne(x.K(:,:,m),x.b(:,m),lo,hi,sig,N);
  end
 end
 prob=exp(Z-max(Z,[],2));prob=prob./sum(prob,2);
 tv=max(.5*sum(abs(prob-mean(prob,1)),2));
 if tv<=.025,break;end
end
assert(tv<=.025);w=sum(exp(Z-max(Z,[],'all')),1)';w=w/sum(w);
mask=w>1e-10;kept=ids(mask);pp=w(mask)/sum(w(mask));
fprintf('Joint state evidence log estimates relative to row maximum:\n');disp(Z-max(Z,[],2));
end
function logz=smcOne(K,b,lo,hi,sig,N)
n=numel(b);L=lo+(hi-lo)*rand(1,N);Q=min(hi,max(lo,L.*exp(sig*randn(n,N))));
beta=0;logz=0;iter=0;
while beta<1-1e-12
 v=sum((b-.5*K*Q).*Q,1);mx=max(v);v=v-mx;left=0;right=1-beta;
 for j=1:38
  if j==1,dt=right;else,dt=(left+right)/2;end
  w=exp(dt*v);ess=sum(w)^2/sum(w.^2);
  if ess>=.74*N
   left=dt;if j==1,break;end
  else
   right=dt;
  end
 end
 beta=beta+left;w=exp(left*v);logz=logz+left*mx+log(mean(w));
 cw=cumsum(w);cw=cw/cw(end);u=((0:N-1)+rand)/N;idx=ones(1,N);ix=1;
 for j=1:N
  while ix<N && cw(ix)<u(j),ix=ix+1;end
  idx(j)=ix;
 end
 Q=Q(:,idx);L=L(idx);
 for sweep=1:3
  R=b-K*Q;
  for j=randperm(n)
   val=Q(j,:);kk=beta*K(j,j);
   if kk<=1e-16,q=min(hi,max(lo,L.*exp(sig*randn(1,N))));
   else
    mu=val+R(j,:)/K(j,j);radius=sqrt((val-mu).^2-2*log(rand(1,N))/kk);
    a=mu-radius;z=mu+radius;
    lower=log(max(a,lo)./L)/sig;upper=log(min(z,hi)./L)/sig;
    lower(a<=lo)=-inf;upper(z>=hi)=inf;
    assert(all(upper>=lower));
    % Invert in the smaller tail to avoid subtracting CDFs near 1.
    flip=lower>0;s=lower(flip);lower(flip)=-upper(flip);upper(flip)=-s;
    pa=.5*erfc(-lower/sqrt(2));pb=.5*erfc(-upper/sqrt(2));
    p=pa+(pb-pa).*rand(1,N);assert(all(p>0 & p<1));
    draw=-sqrt(2)*erfcinv(2*p);draw(flip)=-draw(flip);
    q=min(hi,max(lo,L.*exp(sig*draw)));
   end
   Q(j,:)=q;R=R-K(:,j)*(q-val);
  end
  nc=sum(Q==lo,1);nh=sum(Q==hi,1);
  z=log(Q);z(Q==lo|Q==hi)=0;nz=n-nc-nh;a1=sum(z,1);a2=sum(z.^2,1);
  LL=@(lev)nc.*log(.5*erfc(log(lev/lo)/(sqrt(2)*sig)))+nh.*log(.5*erfc(log(hi./lev)/(sqrt(2)*sig)))-.5*(a2-2*a1.*log(lev)+nz.*log(lev).^2)/sig^2;
  level=LL(L)+log(rand(1,N));a=lo*ones(1,N);z=hi*ones(1,N);todo=true(1,N);
  while any(todo)
   v=a+(z-a).*rand(1,N);accept=todo & LL(v)>=level;
   L(accept)=v(accept);todo(accept)=false;low=todo & v<L;a(low)=v(low);high=todo & ~low;z(high)=v(high);
  end
 end
 iter=iter+1;assert(iter<=1500);
end
end

function scoreRuns(folder,ref,S)
assert(all(isfile(fullfile(folder,"E"+(1:4)+"_joint.mat"))),'All joint predictions must be complete before scoring');
% Use only the exact native samples retained for the benchmark. The clocks
% and measurements come from the official four-passage comparison. Repeat
% fixed-prior scoring and require agreement before reporting either method.
history=readtable(fullfile(ref,'curves.csv'),'TextType','string','VariableNamingRule','preserve');
official=readtable(fullfile(ref,'scores.csv'),'TextType','string','VariableNamingRule','preserve');
names=string(S.model.config.protected_names(:));scores=table;diagTab=table;
for j=1:4
 k=S.evalIdx(j);id=S.ids(k);e="E"+j;t=S.P{k}.t(:);
 X=load(fullfile(folder,e+"_joint.mat"));assert(X.id==id);
 B=load(fullfile(ref,id+"_Blueprint.mat"),'pred','paths','diagnostics');
 assert(B.diagnostics.passed);O=official(official.model=="Blueprint"&official.event==e,:);
 V=load(fullfile(ref,id+"_validation.mat"),'validation_cutoff_Hz');
 for k2=1:4
  v=history(history.event==e&history.model=="Blueprint"&history.target==names(k2),:);
  V.native_time{k2}=v.time_s+S.P{k}.kin(2);
  V.native_truth{k2}=v.measured;V.native_score_mask{k2}=true(height(v),1);
  assert(isfinite(V.validation_cutoff_Hz(k2)));
 end
 for method=["fixed_prior","joint_modal"]
  if method=="fixed_prior",Z=B;else,Z=X;end
  [sc,~]=kw916_score(V,t,Z.pred,Z.paths,names);assert(isequal(O.target,sc.target)&&isequal(O.n,sc.n_timestamps));
  if method=="fixed_prior"
   check=max(abs(sc{:,{'coverage','width','NRMSE'}}-O{:,{'coverage','width','NRMSE'}}),[],'all');
   fprintf('%s original scoring residual %.3g\n',e,check);assert(check<1e-6,'Benchmark validation mismatch');
  end
  sc.event=repmat(e,4,1);sc.id=repmat(id,4,1);sc.track=repmat(string(S.P{k}.track),4,1);sc.method=repmat(method,4,1);scores=[scores;sc]; %#ok<AGROW>
 end
 st=string(X.stateids(X.best));mass=X.weight(X.best);essState=1/sum(X.weight.^2);
 diagTab=[diagTab;table(e,id,st,mass,essState,X.particles,X.modal_tv,X.rhat,X.bulk,X.tail,X.draws,X.operatorError,check,...
  'VariableNames',{'role','event','top_state','max_weight','state_ESS','evidence_particles','state_tv','Rhat','bulk_ess','tail_ess','draws','transfer_error','baseline_check'})]; %#ok<AGROW>
end
summary=table;
for label="E1-E4"
 ss=scores;
 for nm=names'
  for v=["fixed_prior","joint_modal"]
   sub=ss(ss.target==nm&ss.method==v,:);
   summary=[summary;table(label,nm,v,height(sub),100*mean(sub.coverage),100*median(sub.NRMSE),100*median(sub.width),...
    'VariableNames',{'set','target','method','count','coveragePct','medianNRMSEpct','medianWidthPct'})]; %#ok<AGROW>
  end
 end
end
writetable(scores,fullfile(folder,'by_passage.csv'));writetable(summary,fullfile(folder,'blueprint_comparison.csv'));writetable(diagTab,fullfile(folder,'checks.csv'));
disp(summary);disp(diagTab);disp(scores(:,{'event','target','method','coverage','NRMSE'}));
end
