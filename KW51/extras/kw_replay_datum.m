function d=kw_replay_datum(e)
% Pagewise equivalent of rb_datum, verified on the matched layout per passage.
nt=size(e.H,1);n=numel(e.q);mb=zeros(4,4,nt);C=zeros(4,4,nt);
for s=1:4
    D=permute(e.fields{s},[2 3 1]);mb(:,s,:)=pagemtimes(D,e.q);
    C=C+pagemtimes(D,'none',D,'transpose')/16;
end
mu=mean(mb,2);Z=mb-mu;C=C+pagemtimes(Z,'none',Z,'transpose')/4;
R=C(1:3,1:3,:);S=R+(.2^2+.05*(R(1,1,:)+R(2,2,:)+R(3,3,:))/3+1e-12).*eye(3);
G=permute(pagemldivide(S,C(1:3,4,:)),[2 1 3]);X=permute(e.H(:,1:3,:),[2 3 1]);
r=permute(e.p.ref,[2 3 1])-mu(1:3,:,:);
offset=reshape(mu(4,:,:)+pagemtimes(G,r),nt,1);
A=reshape(e.H(:,6,:),nt,n)-reshape(pagemtimes(G,X),n,nt)';
k=1:10:nt;w=permute(pagemldivide(S(:,:,k),X(:,:,k)),[2 1 3]);
Q=4*eye(n)+sum(pagemtimes(w,X(:,:,k)),3);rhs=4*e.q+sum(pagemtimes(w,r(:,:,k)),3);
V=Q\eye(n);[q,Vq,ess]=kw_qrule(V*rhs,V);
d=struct('ess',ess,'center',offset+A*q,'h',A,'cov',Vq,'active',e.active);
end
