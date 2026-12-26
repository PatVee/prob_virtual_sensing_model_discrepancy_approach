function f=kw_replay_predict(e,c)
s=c.scale;g=[s*ones(1,5) 1 1];H=e.H.*g;Z=e.Z.*g;M=cat(3,H,Z);n=numel(e.q);
mu=mean(c.coeff,2);same=strcmp(c.tracks,e.p.track);mu=(mu+sum(c.coeff(:,same),2))/(1+nnz(same));
ii=1:10:size(M,1);X=M(ii,1:3,:)./c.noise(1:3);X=reshape(X,[],size(M,3));
y=e.p.ref(ii,:)./c.noise(1:3);P=blkdiag(4*eye(n),c.C\eye(size(c.C)));
V=(P+X'*X)\eye(size(P));m=V*(P*[e.q;mu]+X'*y(:));
[q,Vq,ess]=kw_qrule(m(1:n),V(1:n,1:n));I=n+1:numel(m);T=(V(1:n,1:n)\V(1:n,I))';
b=m(I)+T*(q-m(1:n));Vb=V(I,I)-T*V(1:n,I)+T*Vq*T';
cm=[Vq,Vq*T';T*Vq,Vb];est=[q;b];nt=size(H,1);
loadPart=reshape(reshape(H,[],n)*q,nt,7);bearing=reshape(reshape(Z(:,:,1:20),[],20)*b(1:20),nt,7);
modal=zeros(nt,7);if numel(b)>20,modal=reshape(reshape(Z(:,:,21:end),[],numel(b)-20)*b(21:end),nt,7);end
f=struct('mean',loadPart+bearing+modal,'design',M,'est',est,'cov',cm,'load',loadPart,'bearing',bearing,'modal',modal,'noise',c.noise,'ess',ess,'q',q);
end
