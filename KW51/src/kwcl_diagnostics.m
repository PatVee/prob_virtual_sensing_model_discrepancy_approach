function D=kwcl_diagnostics(chains)
% Rank-normalized split/folded R-hat and Geyer bulk/tail ESS.
% Input draws x parameters x chains; diagnostic thresholds are not fit to targets.
N=size(chains,1);h=floor(N/2);x=cat(3,chains(1:h,:,:),chains(end-h+1:end,:,:));
p=size(x,2);rh=zeros(1,p);bulk=rh;tail=rh;
for j=1:p
 a=reshape(x(:,j,:),h,[]);z=normal_ranks(a);fold=normal_ranks(abs(a-median(a(:))));
 rh(j)=max(rhat(z),rhat(fold));bulk(j)=ess(z);
 q=quantile(a(:),[.05 .95]);tail(j)=min(ess(double(a<=q(1))),ess(double(a>=q(2))));
end
D=struct('max_rhat',max(rh),'min_bulk_ess',min(bulk),'min_tail_ess',min(tail));
end
function z=normal_ranks(a)
r=tiedrank(a(:));z=reshape(-sqrt(2)*erfcinv(2*(r-.375)/(numel(r)+.25)),size(a));
end
function r=rhat(a)
if max(a(:))==min(a(:)),r=1;return;end
n=size(a,1);W=mean(var(a,0,1));B=n*var(mean(a,1),0,2);r=sqrt(((n-1)/n*W+B/n)/max(W,1e-30));
end
function e=ess(a)
[n,m]=size(a);if max(a(:))==min(a(:)),e=n*m;return;end
v=mean(var(a,0,1));vp=(n-1)/n*v+var(mean(a,1),0,2);
f=fft(a-mean(a,1),2*n,1);ac=real(ifft(f.*conj(f),[],1))/n;
rho=1-(v-mean(ac(1:n,:),2))/max(vp,1e-30);rho(1)=1;
pair=sum(reshape(rho(1:2*floor(n/2)),2,[]),1);k=find(pair<0,1);if ~isempty(k),pair=pair(1:k-1);end
pair=cummin(pair);tau=max(-1+2*sum(pair),1/log10(m*n));e=min(m*n/tau,m*n);
end
