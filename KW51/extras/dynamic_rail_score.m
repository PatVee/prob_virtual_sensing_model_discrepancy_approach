function [history,C,loads,checks]=dynamic_rail_score(delta,X,p,cal,aux,base,clk,control)
% Condition on the same three references, stride and priors as the frozen run.
t=p.t(:);nt=numel(t);ns=size(delta,1);idx=1:10:nt;nq=numel(base.bogie_nominal_kN);
same=strcmp(cal.tracks,p.track);mu=mean(cal.coeff,2);
prior=[base.bogie_nominal_kN(:)/200;(mu+sum(cal.coeff(:,same),2))/(1+sum(same))];
precision=blkdiag(4*eye(nq),cal.C\eye(size(cal.C)));
R=reshape(permute(delta(:,idx,1:3),[1 3 2]),ns,[])';
rm=mean(R,2);A=(R-rm)/sqrt(ns);y=reshape(p.ref(idx,:)',[],1);
xr=reshape(permute(X(idx,1:3,:),[2 1 3]),[],numel(prior));
L=chol(A*A'+kron(eye(numel(idx)),diag(cal.noise(1:3).^2)),'lower');
sx=L'\(L\xr);V=(precision+xr'*sx)\eye(numel(prior));
ms=V*(precision*prior+sx'*(y-rm));
[q,Vq]=rb_bounded(ms(1:nq),V(1:nq,1:nq));loads=200*q;
i=nq+1:numel(prior);link=V(i,1:nq)/V(1:nq,1:nq);
state=[q;ms(i)+link*(q-ms(1:nq))];
vv=[Vq,Vq*link';link*Vq,V(i,i)-link*V(1:nq,i)+link*Vq*link'];
beta=A'*(L'\(L\(y-rm-xr*state))); cross=A'*sx;
xt=X(:,4:7,:);xt(:,4,:)=xt(:,4,:)-xt(:,3,:);xt(:,3,:)=0;
history=cell(1,4);C=cell(1,4);checks=table();z=1.95996398454;
for j=1:4
    h=reshape(delta(:,:,j+3),ns,[])';u=mean(h,2);B=(h-u)/sqrt(ns);
    T=reshape(xt(:,j,:),nt,[]);ts=clk.native_time{j}(:);cut=clk.validation_cutoff_Hz(j);
    fun=@(x) rb_project(x,t,ts,cut);
    bp=fun(B);tp=fun(T);datum=zeros(size(ts));noise=cal.noise(j+3);
    fit=T*state+u+B*beta;
    if j>=3
        ad=fun(aux.datum_design);
        datum=sqrt(max(0,sum((ad*aux.datum_cov).*ad,2))+aux.datum_noise^2);
        fit=fit+aux.mean(:,6);
        if j==3,noise=0;else,noise=cal.relative_noise;end
    end
    mat=bp*A';C{j}=mat;sol=L\mat';
    vm=max(0,sum(bp.^2,2)-sum(sol.^2,1)');xp=tp-bp*cross;
    sd=sqrt(max(0,sum((xp*vv).*xp,2))+vm+noise^2)+datum;
    pm=fun(fit);history{j}=[pm,pm-z*sd,pm+z*sd];
    if control
        target=string(clk.labels{j});exp=base.(target);
        meanError=max(abs(pm-exp.mean(:)),[],'omitnan');
        sdError=max(abs(sd-(exp.upper(:)-exp.lower(:))/(2*z)),[],'omitnan');
        loadError=max(abs(loads(:)-base.bogie_kN(:)));
        assert(max([meanError sdError loadError])<1e-6,'Frozen posterior mismatch %s',target);
        checks=[checks;table(target,meanError,sdError,loadError)];
    end
end
end
