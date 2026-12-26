function fit_final_cs(folder,g)
%FIT_FINAL_CS Independently fit the three CS rows in Table 4.
% g is the results directory created by the KW51 core analysis.
% Only D1-D16 displacements are present. No target files are opened here.
S=load(fullfile(g,'prepared.mat'),'dev','evalIdx','ids','split','model','tw','ev','P','dm','c2','c','dc');
assert(isequal(S.split.role(S.dev),"D"+(1:16)') && isequal(S.split.role(S.evalIdx),"E"+(1:4)'));
assert(isempty(intersect(S.dev,S.evalIdx)) && numel(unique(S.ids))==20);
assert(all(cellfun(@(p)isempty(p.disp),S.P(S.evalIdx))));
C={g20_twolearn(S.tw(S.dev)),rb_learn(S.ev(S.dev))};
dc=rb_datum_learn(S.dm(S.dev),S.P(S.dev));
assert(abs(dc.gain-S.dc.gain)<1e-8);saved={S.c2,S.c};
for m=1:2
    c=C{m};assert(isequal(string(c.dev(:)),S.ids(S.dev)) && size(c.coeff,1)==10*m+3);
    assert(norm(c.coeff-saved{m}.coeff,'fro')<1e-6 && abs(c.scale-saved{m}.scale)<1e-8);
    assert(norm(c.C-saved{m}.C,'fro')<1e-6);
end
B=S.model.bank;
assert(isequal(size(B.output_modes),[7 50]) && B.leuven_kxx_N_m==0);
labels=reshape(string(B.labels),1,[]);
assert(isequal(labels,["sgBD1011A","sgBD1415A","sgBD2728A","sgBD1718C","sgBD2324C","dABLA","dABLC"]));
calibration=struct('two',C{1},'four',C{2},'datum',dc,'split',S.split);
save(fullfile(folder,'development.mat'),'calibration','-v7');
fprintf('D1-D16 scales %.7f, %.7f. Common displacement gain %.7f.\n',C{1}.scale,C{2}.scale,dc.gain);
for j=1:4
    k=S.evalIdx(j);p=S.P{k};
    assert(string(p.id)==S.ids(k) && p.isEval && string(p.track)==S.split.track(k));
    nt=numel(p.t);assert(abs(median(diff(p.t))-.02)<1e-8 && all(isfinite(p.ref),'all'));
    result=struct('tag',"E"+j,'id',S.ids(k),'time',p.t(:),'entry',p.kin(2),'track',string(p.track),'labels',labels);
    ev={S.tw{k},S.ev{k}}; nq=size(ev{1}.H,3);assert(nq==6+6*(j==1));
    for id=1:3
        % No fitted bearing term, two translating bearings, four translating bearings.
        m=id-1; e=ev{max(1,m)};
        assert(isempty(e.p.disp) && isequal(e.p.ref,p.ref));
        sd=.2*ones(1,3);idx=1:nt;
        if m==0
            mu=zeros(0,1);L=zeros(0);Z=zeros(nt,7,0);s=1;
        else
            c=C{m};same=strcmp(c.tracks,p.track);
            mu=(mean(c.coeff,2)+sum(c.coeff(:,same),2))/(1+nnz(same));
            L=chol((c.C+c.C')/2,'lower');Z=e.Z;s=c.scale;
            sd=reshape(c.noise(1:3),1,3);idx=1:10:nt;
        end
        mult=[repmat(s,1,5) 1 1];H=e.H.*mult;Z=Z.*mult;nb=numel(mu);
        % Whiten then normalise. With sigma=0.2 the unwhitened L1 weight
        % on unit reference columns is 0.2*sqrt(2*log(50)).
        M=B.output_modes.*mult';norms=vecnorm(M(1:3,:)./sd(:),2,1);
        assert(all(norms>1e-8*max(norms)));M=M./norms;
        F=build_dict(M(1:3,:)./sd(:),sqrt(2*log(50)));
        prior=zeros(nt,7);U=zeros(3*numel(idx),0);
        if nb>0
            prior=reshape(reshape(Z,nt*7,nb)*mu,nt,7);
            U=reshape(Z(idx,1:3,:)./sd,[],nb)*L;
        end
        Y=(p.ref(idx,:)-prior(idx,1:3))./sd;
        A=[reshape(H(idx,1:3,:)./sd,[],nq),U];
        assert(rank(A(:,1:nq))==nq);
        T=diag([zeros(nq,1);ones(nb,1)]);
        lo=[.6*ones(nq,1);-inf(nb,1)];hi=[2.2*ones(nq,1);inf(nb,1)];
        init=[ones(nq,1);zeros(nb,1)];
        w0=boxsolve(A'*A+T,-A'*Y(:),lo,hi,init);
        [w,coef,info]=identify(Y,A,F,lo,hi,w0,T);
        alt=identify(Y,A,F,lo,hi,[2.2*ones(nq,1);zeros(nb,1)],T);
        info.start_kN=norm(alt(1:nq)-w(1:nq),inf)*200;
        assert(info.start_kN<1e-3 && norm(w-alt,inf)<1e-4,'Start check failed');
        low=lo;low(1:nq)=.5;lower=identify(Y,A,F,low,hi,w,T);
        known=[linspace(.81,1.76,nq)';zeros(nb,1)];
        recovered=identify(reshape(A*known,numel(idx),3),A,F,lo,hi,init,T);
        info.synthetic_kN=200*norm(known(1:nq)-recovered(1:nq),inf);
        assert(info.synthetic_kN<1e-3,'Synthetic check failed');
        % Dual feasibility for L1 mode penalties, bounded bogie loads and standardised bearings.
        r=Y-reshape(A*w,numel(idx),3)-coef*F.D';
        u=r*min(1,F.lambda/max(abs(r*F.D),[],'all'));v=A'*u(:);
        dual=Y(:)'*u(:)-.5*sum(u(:).^2)-sum(max(.6*v(1:nq),2.2*v(1:nq)))-.5*sum(v(nq+1:end).^2);
        info.relativeGap=abs(info.loss-dual)/max(info.loss,1);
        assert(info.relativeGap<1e-5,'Optimality gap too large');
        q=w(1:nq);b=mu+L*w(nq+1:end);
        y=reshape(reshape(H,nt*7,nq)*q,nt,7);
        if nb>0,y=y+reshape(reshape(Z,nt*7,nb)*b,nt,7);end
        [~,~,alpha,info.kktAll]=profile((p.ref-y(:,1:3))./sd,F);
        assert(max(abs(alpha(idx,:)-coef),[],'all')<1e-5 && info.kktAll<1e-5);
        datum=zeros(nt,1);
        if m==2
            % Use this CS fit's own q, never a saved evaluation displacement or load.
            datum=dc.gain*common_center(e,ev{1}.H,q);
            y(:,7)=datum+y(:,7)-y(:,6);y(:,6)=datum;
        end
        pred=y+alpha*M';assert(all(isfinite(pred),'all'));
        result.models{id}=struct('load_kN',200*q,'lower100_kN',200*lower(1:nq),'bearing',b,...
          'alpha',sparse(alpha),'dictionary',M,'prediction',pred,'datum',datum,'base',y,...
          'noise',sd,'step_s',.02*(idx(2)-idx(1)),'diagnostics',info);
        fprintf('E%d CS%d stride %d total %.3f kN floor %d KKT %.3g relgap %.3g\n',j,2*m,idx(2)-idx(1),200*sum(q),nnz(abs(q-.6)<1e-6),info.loadKKT,info.relativeGap);
    end
    save(fullfile(folder,"E"+j+"_final.mat"),'result','-v7');
end
end

function d=common_center(e,twoH,q)
% Equivalent to the offset and load sensitivity in rb_datum. Only the
% nominal workshop template enters the restraint moments. No second load fit.
n=numel(q);nt=size(twoH,1);d=zeros(nt,1);
assert(max(abs(e.q(:)*200-repmat([263.4 233.2 189.3 189.3 233.2 263.4]',n/6,1)))<1e-5);
for i=1:nt
    mb=zeros(4);C=zeros(4);
    for s=1:4
        D=reshape(e.fields{s}(i,:,:),4,n);mb(:,s)=D*e.q(:);C=C+.25*(D*D')/4;
    end
    mu=mean(mb,2);Z=mb-mu;C=C+Z*Z'/4;R=C(1:3,1:3);
    S=R+(.2^2+.05*trace(R)/3+1e-12)*eye(3);G=C(4,1:3)/S;
    X=reshape(twoH(i,1:3,:),3,n);v=e.p.ref(i,:)'-mu(1:3);
    d(i)=mu(4)+G*v+(reshape(twoH(i,6,:),1,n)-G*X)*q;
end
end

function [q,coef,info]=identify(Y,A,F,lo,hi,q,T)
% Minimise the L1-profiled convex loss with box constraints on each load.
% No quadratic prior or L1 penalty is placed on the bogie loads.
n=numel(q);nt=size(Y,1);U=reshape(A,nt,3,n);
for it=1:120
    [f,res,coef,kkt,id]=profile(Y-reshape(A*q,nt,3),F);
    f=f+.5*q'*T*q; g=T*q-A'*res(:); pg=q-min(max(q-g,lo),hi);
    if norm(pg,inf)<4e-7,break;end
    P=reshape(F.proj(id,:),nt,3,3);V=zeros(size(U));
    for l=1:3
        for b=1:3,V(:,l,:)=V(:,l,:)+P(:,l,b).*U(:,b,:);end
    end
    H=A'*reshape(V,[],n);H=(H+H')/2+T;
    % Negligible damping only in the search direction, not in the objective.
    H=H+max(1,norm(H,inf))*1e-13*eye(n);
    d=boxsolve(H,g,lo-q,hi-q,zeros(n,1));
    if g'*d>=0,d=-pg;end
    step=1;
    while true
        qn=min(max(q+step*d,lo),hi);
        fn=profile(Y-reshape(A*qn,nt,3),F)+.5*qn'*T*qn;
        if fn<=f+1e-4*(qn-q)'*g+2e-12*max(1,f),break;end
        step=step/2;assert(step>=1e-12,'Line search failed.');
    end
    q=qn;
end
assert(it<120 && norm(pg,inf)<1e-6 && kkt<1e-6,'Optimality check failed. it %d pg %g mode %g',it,norm(pg,inf),kkt);
info=struct('steps',it,'loss',f,'kkt',kkt,'loadKKT',norm(pg,inf),...
    'activeTimes',nnz(any(abs(coef)>1e-8,2)),'maxActive',max(sum(abs(coef)>1e-8,2)));
end

function x=boxsolve(H,g,lb,ub,x)
% Active-set solve of a small positive definite bound-constrained quadratic.
n=numel(g);fixed=zeros(n,1);x=min(max(x,lb),ub);
for it=1:200
    free=fixed==0;grad=H*x+g;d=zeros(n,1);
    if any(free),d(free)=-H(free,free)\grad(free);end
    step=ones(n,1);l=d<0;u=d>0;
    step(l)=(lb(l)-x(l))./d(l);step(u)=(ub(u)-x(u))./d(u);
    [a,k]=min(step);x=min(max(x+max(0,min(1,a))*d,lb),ub);
    if a<1-1e-13
        fixed(k)=sign(d(k));if fixed(k)<0,x(k)=lb(k);else,x(k)=ub(k);end
        continue;
    end
    [viol,k]=max(fixed.*(H*x+g));
    if viol<=1e-9,return;end
    fixed(k)=0;
end
error('Box solver failed.');
end

function F=build_dict(D,lambda)
% Exact L1 fit for three reference channels via the signed convex hull.
A=[D,-D];faces=sort(convhulln(A'),2);
edge=unique([faces(:,[1 2]);faces(:,[1 3]);faces(:,[2 3])],'rows');
sets={(1:size(A,2))',edge,sortrows(faces)};
F.D=D;F.lambda=lambda;F.support={[]};F.inverse={[]};F.matrix={[]};F.proj=reshape(eye(3),1,9);
for n=1:3
    for k=1:size(sets{n},1)
        j=sets{n}(k,:);B=A(:,j);G=B'*B;if rcond(G)<1e-12,continue;end
        F.support{end+1}=j;F.matrix{end+1}=B;F.inverse{end+1}=G\eye(n);
        [Q,~]=qr(B,0);F.proj(end+1,:)=reshape(eye(3)-Q*Q',1,9);
    end
end
end
function [f,res,coef,kkt,id]=profile(r,F)
% With bearing coefficients given, profile out the time-specific CS weights.
% A feasible signed active set reduces the squared objective by v'*(G\v).
nt=size(r,1);nm=size(F.D,2);lambda=F.lambda;
active=max(abs(r*F.D),[],2)>lambda;sel=find(active);x=r(sel,:);
best=zeros(numel(sel),1);which=ones(numel(sel),1);
for h=2:numel(F.support)
    v=x*F.matrix{h}-lambda;c=v*F.inverse{h};gain=sum(v.*c,2);
    use=all(c>=0,2) & gain>best+2e-13;
    which(use)=h;best(use)=gain(use);
end
id=ones(nt,1);id(sel)=which;coef=zeros(nt,nm);
for h=unique(which(:))'
    if h==1,continue;end
    rows=sel(which==h);j=F.support{h};a=(r(rows,:)*F.matrix{h}-lambda)*F.inverse{h};
    coef(rows,mod(j-1,nm)+1)=a.*(1-2*(j>nm));
end
res=r-coef*F.D';f=.5*sum(res(:).^2)+lambda*sum(abs(coef(:)));
if nargout>3
    dual=res*F.D;use=abs(coef)>1e-8;
    kkt=max([0;abs(dual(:))-lambda;abs(dual(use)-lambda*sign(coef(use)))]);
end
end
