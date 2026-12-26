function [mid,C,ess]=kw_qrule(mu,V)
% Exact same posterior bounds and deterministic quadrature as rb_bounded.
% Only if its ESS check fails, refine with a restrictive coordinate first.
try
 [mid,C,ess]=rb_bounded(mu,V);return
catch ME
 if ~contains(ME.message,'Insufficient bounded-load quadrature support'),rethrow(ME);end
end
mu=mu(:);n=numel(mu);sd=sqrt(diag(V));
[~,ord]=sort(min(mu-.6,2.2-mu)./sd,'ascend');m=mu(ord);H=V(ord,ord);
prime=[2 3 5 7 11 13 17 19 23 29 31 37 41 43 47 53 59 61];L=chol((H+H')/2,'lower');
previous=[];lastcov=[];ok=false;
for N=[8192 16384 32768 65536 131072 262144]
 z=zeros(N,n);logw=zeros(N,1);
 for j=1:n
    base=prime(j);k=(1:N)';u=zeros(N,1);f=1/base;
    while any(k),u=u+mod(k,base)*f;k=floor(k/base);f=f/base;end
    cm=m(j)+z(:,1:j-1)*L(j,1:j-1)';a=(.6-cm)/L(j,j);b=(2.2-cm)/L(j,j);
    flip=a>0;lo=a;hi=b;lo(flip)=-b(flip);hi(flip)=-a(flip);
    lo=.5*erfc(-lo/sqrt(2));hi=.5*erfc(-hi/sqrt(2));d=hi-lo;
    assert(any(d>0));z(:,j)=-sqrt(2)*erfcinv(2*max(realmin,min(1-eps,lo+u.*d)));
    z(flip,j)=-z(flip,j);logw=logw+log(d);
 end
 w=exp(logw-max(logw));w=w/sum(w);ess=1/sum(w.^2);
 q=zeros(N,n);q(:,ord)=m'+z*L';mid=q'*w;dq=q-mid';C=(dq.*w)'*dq;
 if ~isempty(previous)
    drift=200*max(abs(mid-previous));covdrift=norm(C-lastcov,'fro')/max(eps,norm(C,'fro'));
    if ess>100 && drift<0.10 && covdrift<0.025,ok=true;break;end
 end
 previous=mid;lastcov=C;
end
fprintf('Adaptive rule: N=%d ESS=%.2f max mean change=%.5f kN cov change=%.5g\n',N,ess,drift,covdrift);
assert(all(mid>=.6 & mid<=2.2)&&ess>100,'Conditional support failure.');
if ~ok,warning('Inspect quadrature convergence for this case');end
end
