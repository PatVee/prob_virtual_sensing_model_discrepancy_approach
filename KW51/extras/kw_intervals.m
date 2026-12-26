function kw_intervals(g,out)
% Changes in load prior, temporal spacing, measurement noise and interval type.
events=1:4; if ~isfolder(out),mkdir(out);end
split=readtable(fullfile(g,'split.csv'),'TextType','string');
f=fullfile(g,'prepared.mat'); M=matfile(f);
w=load(f,'c','dc','ids','dev','evalIdx'); cal=w.c; dc=w.dc;
assert(isequal(string(cal.dev(:)),string(w.ids(w.dev))) && numel(w.dev)==16);
assert(isequal(string(w.ids(:)),split.event) && isequal(split.role(w.evalIdx),"E"+(1:4)'));
assert(isequal(split.role(w.dev),"D"+(1:16)'));
for ev=events(:)'
    evalone(ev,w.evalIdx(ev),M,g,split,cal,dc,out);
end
if all(isfile(fullfile(out,"E"+(1:4)+"_scores.csv")))
    summarise(out);
end
end

function evalone(ev,ix,M,g,split,cal,dc,out)
event="E"+ev; id=split.event(ix); tic
tmp=M.ev(1,ix); e=tmp{1}; tmp=M.dm(1,ix); datum=tmp{1}; clear tmp
p=e.p; assert(strcmp(p.id,id) && p.isEval && isempty(p.disp));
t=p.t(:); nt=numel(t); q0=e.q(:); nq=numel(q0);
names=["sgBD1718C","sgBD2324C","dABLA","dABLC"];
% Sensor filtering cutoffs from native KW51 validation metadata.
v=load(fullfile(g,id+"_validation.mat"),'validation_cutoff_Hz');
cut=v.validation_cutoff_Hz(:)';
assert(numel(cut)==4 && all(isfinite(cut)) && all(cut>0));
z=1.95996398454;
b=load(fullfile(g,id+"_Four_predictions.mat"),'M916'); base=b.M916;
assert(max(abs(base.time_s(:)-t))<1e-10 && all(q0*200==base.bogie_nominal_kN(:)));
mult=[repmat(cal.scale,1,5),1,1];
X=cat(3,e.H,e.Z).*reshape(mult,1,7,1);
xt=X(:,4:7,:); xt(:,4,:)=xt(:,4,:)-xt(:,3,:); xt(:,3,:)=0;
mu=mean(cal.coeff,2); same=strcmp(cal.tracks,p.track);
prior=[q0;(mu+sum(cal.coeff(:,same),2))/(1+sum(same))];
d=load(fullfile(fileparts(out),'inputs',event+".mat"),'delta');
delta=d.delta; clear d
assert(isequal(size(delta),[916 nt 7]));
for j=1:4
    h=reshape(delta(:,:,j+3),916,[])'; u{j}=mean(h,2); B{j}=(h-u{j})/sqrt(916);
    T{j}=reshape(xt(:,j,:),nt,[]); ts=base.(names(j)).t(:);
    Bp{j}=rb_project(B{j},t,ts,cut(j)); Tp{j}=rb_project(T{j},t,ts,cut(j));
    ds{j}=zeros(size(ts));
    if j>=3
        ad=rb_project(dc.gain*datum.h,t,ts,cut(j));
        ds{j}=sqrt(max(0,sum((ad*datum.cov).*ad,2))+dc.(['rms_' p.track])^2);
    end
end
clear h
settings=["primary","prior_50kN","prior_200kN","uniform_prior","half_ref_noise","double_ref_noise", ...
          "dt10","dt40","dt10_rho5","dt20_rho5","dt40_rho5","dt20_rho8"];
strides=[10 10 10 10 10 10 5 20 5 10 20 10]; rho10s=[zeros(1,8) .5 .5 .5 .8];
priorSD=[100 50 200 Inf repmat(100,1,8)]; refScale=[1 1 1 1 .5 2 ones(1,6)];
checks=table(); stats=table(); scores=table();
for k=1:numel(settings)
    setting=settings(k); stride=strides(k); rho10=rho10s(k); idx=1:stride:nt; m=numel(idx);
    dt=stride*median(diff(t)); rho=rho10^(stride/10);
    precision=blkdiag((200/priorSD(k))^2*eye(nq),cal.C\eye(size(cal.C)));
    rb=reshape(permute(delta(:,idx,1:3),[1 3 2]),916,[]);
    rm=mean(rb,1)'; A=(rb'-rm)/sqrt(916);
    xr=reshape(permute(X(idx,1:3,:),[2 1 3]),[],numel(prior)); y=reshape(p.ref(idx,:)',[],1);
    noise=kron(toeplitz(rho.^(0:m-1)),diag((refScale(k)*cal.noise(1:3)).^2));
    L=chol(A*A'+noise,'lower'); sx=L'\(L\xr); V=(precision+xr'*sx)\eye(numel(prior));
    mstate=V*(precision*prior+sx'*(y-rm));
    [q,Vq,ess,qn,wt]=bounded_nodes(mstate(1:nq),V(1:nq,1:nq));
    I=nq+1:numel(prior); link=V(I,1:nq)/V(1:nq,1:nq);
    state=[q;mstate(I)+link*(q-mstate(1:nq))]; bearingCond=V(I,I)-link*V(1:nq,I);
    vb=bearingCond+link*Vq*link'; cov=[Vq,Vq*link';link*Vq,vb];
    beta=A'*(L'\(L\(y-rm-xr*state))); cross=A'*sx;
    bogieSD=200*median(sqrt(diag(Vq))); totalSD=200*sqrt(sum(Vq,'all'));
    totalMean=200*sum(q); meanAbsLoadShift=mean(abs(200*q-base.bogie_kN(:)));
    stats=[stats;table(event,id,setting,stride,dt,rho10,bogieSD,totalSD,totalMean,meanAbsLoadShift,ess)]; %#ok<AGROW>
    for j=1:4
        target=names(j); ref=base.(target); ts=ref.t(:);
        fit=T{j}*state+u{j}+B{j}*beta;
        if j>=3, fit=fit+dc.gain*datum.center; end
        means{k,j}=rb_project(fit,t,ts,cut(j));
        bp=Bp{j}; sol=L\(A*bp'); varModal=max(0,sum(bp.^2,2)-sum(sol.^2,1)');
        xp=Tp{j}-bp*cross; noiseY=cal.noise(j+3);
        if j==3, noiseY=0; elseif j==4, noiseY=cal.relative_noise; end
        sd{k,j}=sqrt(max(0,sum((xp*cov).*xp,2))+varModal+noiseY^2)+ds{j};
        if k==1
            errMean=max(abs(ref.mean-means{k,j}),[],'omitnan');
            errSD=max(abs((ref.upper-ref.lower)/(2*z)-sd{k,j}),[],'omitnan');
            errLoad=max(abs(200*q-base.bogie_kN(:)));
            checks=[checks;table(event,id,target,errMean,errSD,errLoad)]; %#ok<AGROW>
            assert(max([errMean errSD errLoad])<1e-6,'Baseline mismatch %s %s %.5g %.5g %.5g',event,target,errMean,errSD,errLoad);
            xc=xp(:,1:nq)+xp(:,I)*link;
            conditionalVar=sum((xp(:,I)*bearingCond).*xp(:,I),2)+varModal+noiseY^2;
            assert(min(conditionalVar)>-1e-8); sc=sqrt(max(conditionalVar,0));
            loadNodes=qn-q'; weights=wt; xMix{j}=xc; scope{j}=sc;
        end
    end
end
clear B Bp delta sol rb L A bp
% Use only saved scoring timestamps to locate the 95% intervals.
% Amplitudes are opened separately after all variants and bounds are frozen.
opts=detectImportOptions(fullfile(g,'curves.csv'),'TextType','string');
opts.SelectedVariableNames={'event','model','target','time_s'};
clocks=readtable(fullfile(g,'curves.csv'),opts);
for j=1:4
    target=names(j); ref=base.(target); ts=ref.t(:);
    Tscore=clocks.time_s(clocks.event==event & clocks.model=="Four" & clocks.target==target);
    [found,ixScore]=ismembertol(Tscore,ts-p.kin(2),1e-8,'DataScale',1);
    assert(all(found) && all(diff(ixScore)>0)); indices{j}=ixScore;
    loc=means{1,j}(ixScore); datumSD=ds{j}(ixScore); coreSD=sd{1,j}(ixScore)-datumSD;
    low=zeros(size(loc)); high=low;
    for i=1:numel(loc)
        r=ixScore(i); shifts=loadNodes*xMix{j}(r,:)'; sf=scope{j}(r); h=coreSD(i);
        assert(abs(shifts'*weights)<1e-7 && abs(sqrt(max(0,(shifts.^2)'*weights)+sf^2)-h)<1e-6);
        lo=mixq(shifts,sf,weights,.025,h,z); hi=mixq(shifts,sf,weights,.975,h,z);
        low(i)=loc(i)+lo-z*datumSD(i); high(i)=loc(i)+hi+z*datumSD(i);
    end
    qlo{j}=low; qhi{j}=high;
end
truth=readtable(fullfile(g,'curves.csv'),'TextType','string');
archive=readtable(fullfile(g,'scores.csv'),'TextType','string');
timepoints=table();
for j=1:4
    target=names(j); keep=indices{j}; y=truth.measured(truth.event==event & truth.model=="Four" & truth.target==target);
    span=max(y)-min(y); samples=numel(keep); assert(samples==numel(y) && samples>8 && all(isfinite(y)) && span>0);
    for k=1:numel(settings)+1
        sk=min(k,numel(settings)); if k>numel(settings), sk=1; end
        setting=settings(sk); stride=strides(sk); rho10=rho10s(sk);
        m=means{sk,j}(keep); s=sd{sk,j}(keep); lo=m-z*s; hi=m+z*s;
        if k>numel(settings), setting="quantiles"; lo=qlo{j}; hi=qhi{j}; end
        assert(all(isfinite([lo;hi;m])) && all(hi>lo));
        NRMSE=sqrt(mean((y-m).^2))/span; coverage_pct=100*mean(y>=lo & y<=hi); relative_width=mean(hi-lo)/span;
        if k==1
            a=archive(archive.event==event & archive.model=="Four" & archive.target==target,:);
            assert(height(a)==1 && max(abs([a.NRMSE-NRMSE,a.coverage*100-coverage_pct,a.width-relative_width]))<1e-6);
        end
        scores=[scores;table(event,id,setting,stride,rho10,target,samples,NRMSE,coverage_pct,relative_width)]; %#ok<AGROW>
        timepoints=[timepoints;table(repmat(event,samples,1),repmat(setting,samples,1),repmat(target,samples,1),base.(target).t(keep),m,lo,hi,'VariableNames',{'event','setting','target','t','mean','lo','hi'})]; %#ok<AGROW>
    end
end
writetable(checks,fullfile(out,event+"_checks.csv")); writetable(stats,fullfile(out,event+"_loads.csv"));
save(fullfile(out,event+"_intervals.mat"),'timepoints','-v7');
writetable(scores,fullfile(out,event+"_scores.csv"));
fprintf('%s completed in %.1fs. Max error [mu,SD,load] = %s\n',event,toc,mat2str(max(checks{:,4:6},[],1),5));
end

function summarise(out)
all4=table(); checks=table();
for ie=1:4
    all4=[all4;readtable(fullfile(out,"E"+ie+"_scores.csv"),'TextType','string')]; %#ok<AGROW>
    checks=[checks;readtable(fullfile(out,"E"+ie+"_checks.csv"),'TextType','string')]; %#ok<AGROW>
end
assert(height(all4)==208 && height(checks)==16);
summary=table();
for setting=unique(all4.setting,'stable')'
    for target=unique(all4.target,'stable')'
        r=all4(all4.target==target & all4.setting==setting,:); assert(height(r)==4);
        coverage4=mean(r.coverage_pct); error4=median(r.NRMSE); width4=median(r.relative_width);
        ref=all4(all4.target==target & all4.setting=="primary",:);
        delta4=coverage4-mean(ref.coverage_pct);
        summary=[summary;table(setting,target,coverage4,delta4,error4,width4)]; %#ok<AGROW>
    end
end
writetable(summary,fullfile(out,'comparison.csv')); writetable(all4,fullfile(out,'scores.csv'));
save(fullfile(out,'sensitivity_D16_E4_intervals.mat'),'summary','all4','checks');
fprintf('Max error over all E1-E4 controls [mu SD load]: %s\n',mat2str(max(checks{:,4:6}),6));
end
function [x,atNormal]=mixq(loc,sd,w,p,h,z)
% Invert a weighted normal-mixture CDF using safeguarded Newton iterations.
if h<1e-12, x=0;atNormal=NaN;return;end
zn=sign(p-.5)*z; x=zn*h;
if sd<1e-12
    [v,order]=sort(loc); x=v(find(cumsum(w(order))>=p,1));atNormal=sum(w(loc<=zn*h));return
end
l=min(loc)+zn*sd;r=max(loc)+zn*sd;
dist=(zn*h-loc)/sd;atNormal=w'*(.5*erfc(-dist/sqrt(2)));
if r-l<1e-12*max(1,h),x=(l+r)/2;return;end
x=max(l,min(r,x));
for it=1:80
    d=(x-loc)/sd; residual=w'*(.5*erfc(-d/sqrt(2)))-p;
    if abs(residual)<1e-10,return;end
    if residual>0,r=x;else,l=x;end
    pdf=w'*exp(-.5*d.^2)/(sqrt(2*pi)*sd);v=x-residual/max(realmin,pdf);
    if ~isfinite(v)||v<=l||v>=r,v=(l+r)/2;end
    x=v;
end
error('Predictive mixture quantile did not converge');
end

function [mid,C,ess,q,w]=bounded_nodes(mu,V)
% Deterministic sequential normal integration on the load box [0.6,2.2].
prime=[2 3 5 7 11 13 17 19 23 29 31 37 41 43 47 53 59 61];
n=numel(mu);N=4096;L=chol((V+V')/2,'lower');z=zeros(N,n);w=ones(N,1);
for j=1:n
    base=prime(j);k=(1:N)';u=zeros(N,1);f=1/base;
    while any(k),u=u+mod(k,base)*f;k=floor(k/base);f=f/base;end
    m=mu(j)+z(:,1:j-1)*L(j,1:j-1)';a=(.6-m)/L(j,j);b=(2.2-m)/L(j,j);
    flip=a>0;lo=a;hi=b;lo(flip)=-b(flip);hi(flip)=-a(flip);
    lo=.5*erfc(-lo/sqrt(2));hi=.5*erfc(-hi/sqrt(2));d=hi-lo;assert(all(d>0));
    z(:,j)=-sqrt(2)*erfcinv(2*max(realmin,min(1-eps,lo+u.*d)));
    z(flip,j)=-z(flip,j);w=w.*d;
end
w=w/sum(w);q=mu'+z*L';mid=q'*w;dq=q-mid';C=(dq.*w)'*dq;ess=1/sum(w.^2);
assert(ess>100,'Insufficient bounded-load quadrature support.');
end


function v=rb_project(x,t,ts,cut)
v=kw51_filter(x,cut,1/median(diff(t)));v=v-median(v(t>=0&t<1,:),1);v=interp1(t,v,ts,'linear');
end

function y=kw51_filter(x,cutoff,fs)
% Fourth-order Butterworth, zero phase, 15-sample odd-reflection padding.
% Coefficients and forward/backward initial conditions use base MATLAB.
% Fourth-order analogue Butterworth prototype, prewarped bilinear transform.
poles = exp(1i*pi*(5:2:11)/8);
w = tan(pi*cutoff/fs);
a = real(poly((1+w*poles)./(1-w*poles)));
b = (w^4/real(prod(1-w*poles)))*[1 4 6 4 1];
b=b/a(1);a=a/a(1);n=4;edge=15;
assert(size(x,1)>edge,'Record too short for filtering.');
A=[-a(2:end).',[eye(n-1);zeros(1,n-1)]];
zi=(eye(n)-A)\(b(2:end).'-a(2:end).'*b(1));
y=zeros(size(x));
for j=1:size(x,2)
 z=[2*x(1,j)-x(edge+1:-1:2,j);x(:,j);2*x(end,j)-x(end-1:-1:end-edge,j)];
 z=filter(b,a,z,zi*z(1));z=flipud(z);z=filter(b,a,z,zi*z(1));z=flipud(z);
 y(:,j)=z(edge+1:end-edge);
end
end
