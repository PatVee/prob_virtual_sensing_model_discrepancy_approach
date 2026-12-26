function e=g20_twodesign(p,B,J,mode0,mode2,layout)
% Assemble paired axle columns, two Leuven support-translation histories and
% the three non-nominal support-state contrasts under the development load.
E=struct('track',p.track,'rail_offsets_s',p.at-p.at(1),'rail_first_time_s',p.at(1));
k=p.kin;t=p.t(:); tau=E.rail_offsets_s(:);dt=t-k(2);vr=k(1)+k(4)*(p.at(1)-k(2));
travel=k(1)*dt+.5*k(4)*dt.^2; dist=vr*tau(end)+.5*k(4)*tau(end)^2;
pr=min(max(travel/(116.316+dist),0),1);
W=max(0,1-abs(5*pr-(1:5)))*(numel(tau)/12);
if nargin<6,layout=[];end
H=bogieBasis(B,E,t,k,layout);
q=kwm_qempty(size(H,3)); Z=zeros(numel(t),7,10);
for b=1:2
    for j=1:7
        Z(:,j,5*(b-1)+(1:5))=reshape(J(j,b)*W,[],1,5);
    end
end
fields=cell(1,4);
if ~isempty(mode0)
    for r=1:4
        tmp=B;tmp.H0=mode0(:,:,:,r)-mode0(:,:,:,1);tmp.H2=mode2(:,:,:,r)-mode2(:,:,:,1);
        a=bogieBasis(tmp,E,t,k,layout);
        fields{r}=a(:,[1:3 6],:);
        if r>1,Z(:,:,9+r)=reshape(reshape(a,[],numel(q))*q,numel(t),7);end
    end
end
e=struct('p',p,'H',H,'Z',Z,'q',q,'active',pr>0&pr<1,'fields',{fields});
end

function H=bogieBasis(B,E,t,k,layout)
if isempty(layout)
    D=kw51_basis(B,E,t,k);
    H=D(:,:,1:2:end)+D(:,:,2:2:end);
else
    D=kw51_basis(B,E,t,k,1:7,layout.distance);
    % Distribute each assumed axle to its retained bogie parameter.
    H=reshape(reshape(D,[],size(D,3))*layout.weight,size(D,1),size(D,2),[]);
end
end
