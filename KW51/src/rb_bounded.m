function [mid,C,ess,limits]=rb_bounded(mu,V)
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
if nargout>=4
    limits=zeros(n,2);
    for j=1:n
        [values,order]=sort(q(:,j));
        cumulative=cumsum(w(order));
        limits(j,:)=[values(find(cumulative>=.025,1)),values(find(cumulative>=.975,1))];
    end
end
end
