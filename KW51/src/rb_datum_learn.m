function c=rb_datum_learn(D,P)
n=numel(D);num=zeros(n,1);den=num;r=cell(n,1);x=r;
for i=1:n
    ok=D{i}.active&isfinite(P{i}.disp(:,1));x{i}=D{i}.center(ok);r{i}=P{i}.disp(ok,1);
    num(i)=x{i}'*r{i};den(i)=x{i}'*x{i};
end
c.gain=sum(num)/sum(den);
for tr='AB'
    err=[];for i=1:n
        if strcmp(P{i}.track,tr),err=[err;r{i}-x{i}*((sum(num)-num(i))/(sum(den)-den(i)))];end %#ok<AGROW>
    end
    assert(~isempty(err),'A development passage is required on each track.');
    c.(['rms_' tr])=sqrt(mean(err.^2));
end
end
