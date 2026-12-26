function c=g20_twolearn(dev)
% Development uses fixed empty-Desiro bogie resultants, three reference
% strains and two Leuven displacements. Target strains never enter this fit.
D=diff(eye(5));P=kron(eye(2),eye(5)+4*D'*D);
m=size(dev{1}.Z,3);if m>10,P=blkdiag(P,4*eye(m-10));end
scale=fminbnd(@objective,.25,4,optimset('TolX',1e-7,'Display','off'));
n=numel(dev);coeff=zeros(m,n);V=zeros(m,m,n);res=[];ids=cell(n,1);tracks=ids;
for i=1:n
    e=dev{i};[~,coeff(:,i),V(:,:,i)]=profile(e,scale,P);
    F=(expand(e.H,e.q)+expand(e.Z,coeff(:,i))).*[scale*ones(1,5) 1 1];
    y=[e.p.ref e.p.disp];dif=y-F(:,[1:3 6:7]);res=[res;dif(e.active,:)]; %#ok<AGROW>
    ids{i}=e.p.id;tracks{i}=e.p.track;
end
C=cov(coeff')+mean(V,3);C=.75*C+.25*diag(diag(C))+.03^2*eye(m);
r=zeros(1,5);for j=1:5,u=res(:,j);r(j)=sqrt(mean(u(isfinite(u)).^2));end
u=res(:,5)-res(:,4);sr=sqrt(mean(u(isfinite(u)).^2));r(1:3)=max(.2,r(1:3));
c=struct('scale',scale,'coeff',coeff,'C',C,'tracks',{tracks},'dev',{ids}, ...
    'noise',[r(1:3) max(r(1:3))*[1 1] r(4:5)],'relative_noise',sr);
    function loss=objective(s)
        loss=0;for k=1:numel(dev),loss=loss+profile(dev{k},s,P);end
    end
end
function [loss,meanB,V]=profile(e,s,P)
c=[1:3 6:7];y=[e.p.ref e.p.disp];ii=1:10:size(y,1);
factor=[s s s 1 1];sigma=[1 1 1 .05 .05];H=e.H(ii,c,:).*factor;
b=(y(ii,:)-expand(H,e.q))./sigma;
z=e.Z(ii,c,:).*(factor./sigma);A=reshape(z,[],size(z,3));b=b(:);use=isfinite(b);A=A(use,:);b=b(use);
V=(A'*A+P)\eye(size(P));meanB=V*(A'*b);res=b-A*meanB;loss=res'*res+meanB'*P*meanB;
end
function y=expand(X,b)
y=reshape(reshape(X,[],numel(b))*b,size(X,1),size(X,2));
end
