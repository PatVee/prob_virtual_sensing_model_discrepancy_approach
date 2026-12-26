function [J, audit]=g20_lift(K,T,R,dof)
% Columns impose 1 mm at Leuven A or C with the other Leuven bearing at zero.
% Brussels is anchored by the model transformation for every load and lift.
[ok,ix]=ismember([101 201 301 401],round(dof(:)*100));assert(all(ok));
supports=T(ix,:);assert(norm(supports(1:2,:),'fro')<1e-12,'Brussels x must be restrained.');
select=supports(3:4,:);flex=K\select'; compliance=select*flex;
assert(rcond(full(compliance))>1e-12);
lift=flex/compliance; target=[zeros(2);eye(2)];actual=full(supports*lift);
assert(norm(actual-target,'fro')<1e-9,'Imposed support motions are inconsistent.');
J=full(R*T*lift)/1000;
audit=struct('bearing_order',{{'Brussels A','Brussels C','Leuven A','Leuven C'}},'unit_movements_mm',actual,'compliance_condition',cond(full(compliance)));
end
