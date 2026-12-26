function [loads,states,D]=kwcl_sample(K,b,c,seed,varargin)
% Continuous interior plus exact boundary masses of original clipped prior.
% Four Gibbs chains; exact conditional rejection + shared-level slice sampling.
ip=inputParser;addParameter(ip,'Draws',8000);addParameter(ip,'Warmup',4000);parse(ip,varargin{:});
N=ip.Results.Draws;W=ip.Results.Warmup;n=numel(b);lo=c.load_bounds_kN(1)/100;hi=c.load_bounds_kN(2)/100;sig=c.axle_relative_log_sd;
starts=[repmat(lo+.1,n,1),repmat(hi-.1,n,1),linspace(lo,hi,n)',linspace(hi,lo,n)'];states=zeros(N,n+1,4);
for chain=1:4
 rng(seed+1009*(chain-1),'twister');q=starts(:,chain);L=mean(q);r=b-K*q;
 for it=1:W+N
  for i=randperm(n)
   kk=K(i,i);sd=1/sqrt(kk);mu=(r(i)+kk*q(i))/kk;u=log(L);
   curvature=max(0,(1+(log(hi)-u-1)/sig^2)/lo^2);
   if kk<=curvature+1
    best=min(max(mu,lo),hi);
    while true
     qi=min(max(L*exp(sig*randn),lo),hi);
     if log(rand)<=-.5*kk*((qi-mu)^2-(best-mu)^2),break;end
    end
   else
    left=lo;right=hi;
    for jj=1:35
     md=(left+right)/2;derivative=-kk*(md-mu)-(1+(log(md)-u)/sig^2)/md;
     if derivative>0,left=md;else,right=md;end
    end
    md=(left+right)/2;lp=-log(md*sig*sqrt(2*pi))-.5*((log(md)-u)/sig)^2;
    slope=-(1+(log(md)-u)/sig^2)/md;prec=kk-curvature;
    center=(kk*mu+slope-curvature*md)/prec;scale=1/sqrt(prec);
    env=lp+slope*(center-md)+.5*curvature*(center-md)^2-.5*kk*(center-mu)^2;
    wa=lcdf((log(lo)-u)/sig)-.5*kk*(lo-mu)^2;
    wb=lcdf((u-log(hi))/sig)-.5*kk*(hi-mu)^2;
    wc=env+log(scale*sqrt(2*pi))+ldiff((lo-center)/scale,(hi-center)/scale);
    mx=max([wa wb wc]);p=exp([wa wb wc]-mx);
    while true
     v=rand*sum(p);
     if v<p(1),qi=lo;break;end
     if v<p(1)+p(2),qi=hi;break;end
     qi=center+scale*tnorm((lo-center)/scale,(hi-center)/scale);
     actual=-log(qi*sig*sqrt(2*pi))-.5*((log(qi)-u)/sig)^2-.5*kk*(qi-mu)^2;
     envelope=env-.5*prec*(qi-center)^2;
     if log(rand)<=actual-envelope,break;end
    end
   end
   change=qi-q(i);q(i)=qi;r=r-K(:,i)*change;
  end
  height=commonlog(L,q,lo,hi,sig)+log(rand);left=lo;right=hi;
  while true
   candidate=left+(right-left)*rand;
   if commonlog(candidate,q,lo,hi,sig)>=height,L=candidate;break;end
   if candidate<L,left=candidate;else,right=candidate;end
  end
  if it>W,states(it-W,:,chain)=[q;L]';end
 end
end
loads=states(:,1:n,:);D=kwcl_diagnostics(states);D.draws_per_chain=N;D.warmup_per_chain=W;
D.sampler='Mixed-prior Gibbs: exact rejection and bounded slice';
D.passed=D.max_rhat<=1.01&&D.min_bulk_ess>=400&&D.min_tail_ess>=400;
end
function z=lcdf(x)
if x>-35,z=log(.5*erfc(-x/sqrt(2)));else,v=1/x^2;z=-.5*x^2-log(-x)-.5*log(2*pi)+log(1-v+3*v^2-15*v^3+105*v^4);end
end
function z=ldiff(a,b)
if a>0,z=ldiff(-b,-a);return;end
lb=lcdf(b);la=lcdf(a);z=lb+log(-expm1(la-lb));
end
function z=tnorm(a,b)
if b<0,z=-tnorm(-b,-a);return;end
if a>0
 alpha=(a+sqrt(a*a+4))/2;
 while true,z=a-log(rand)/alpha;if z<=b&&log(rand)<=-.5*(z-alpha)^2,return;end,end
elseif b-a<2
 while true,z=a+(b-a)*rand;if log(rand)<=-.5*z*z,return;end,end
else
 while true,z=randn;if z>=a&&z<=b,return;end,end
end
end
function v=commonlog(L,q,lo,hi,sig)
u=log(L);v=0;
for qi=q'
 if qi==lo,v=v+lcdf((log(lo)-u)/sig);elseif qi==hi,v=v+lcdf((u-log(hi))/sig);else,v=v-.5*((log(qi)-u)/sig)^2;end
end
end
