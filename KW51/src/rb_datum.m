function d=rb_datum(e)
% Moment match four restraint cases and integrate over bounded bogie loads.
n=numel(e.q);nt=size(e.H,1);Q=4*eye(n);rhs=4*e.q;
offset=zeros(nt,1);A=zeros(nt,n);
for i=1:nt
    mb=zeros(4,4);C=zeros(4,4);
    for s=1:4
        D=reshape(e.fields{s}(i,:,:),4,n);mb(:,s)=D*e.q;C=C+.25*(D*D')/4;
    end
    mu=mean(mb,2);Z=mb-mu;C=C+Z*Z'/4;R=C(1:3,1:3);
    S=R+(.2^2+.05*trace(R)/3+1e-12)*eye(3);G=C(4,1:3)/S;X=reshape(e.H(i,1:3,:),3,n);
    r=e.p.ref(i,:)'-mu(1:3);offset(i)=mu(4)+G*r;A(i,:)=reshape(e.H(i,6,:),1,n)-G*X;
    if mod(i-1,10)==0,Q=Q+X'/S*X;rhs=rhs+X'/S*r;end
end
V=Q\eye(n);[q,Vq,~]=rb_bounded(V*rhs,V);
d=struct('center',offset+A*q,'h',A,'cov',Vq,'active',e.active);
end
