function T=gb_static(raw,updated,p,out)
% GB_STATIC  Compare nominal and jointly updated stiffnesses for Table 6.
% Suppress only the upper-flange springs in a local copy of each stiffness
% matrix. The bearing DOFs and both FE models used for inference are intact.
assert(isequal(raw.nodes,updated.nodes) && isequal(raw.free,updated.free));
n=size(raw.K,1); f=raw.free;
nominal=raw.K-spdiags(raw.foundation,0,n,n);
combined=updated.K-spdiags(updated.foundation,0,n,n);
assert(norm(updated.foundation-p(4)*raw.foundation)/norm(updated.foundation)<1e-10,...
    'Updated foundation differs from the fitted spring factor.');
assert(norm(combined-p(3)*nominal,'fro')/norm(combined,'fro')<1e-10,...
    'Spring removal did not isolate the updated structural stiffness.');

% Apply 100 kN downward, equally split between the two deck nodes at
% midspan. Report the mean downward displacement and equivalent beam EI.
x=mean(raw.c.bearing_x_m); y=raw.c.girder_y_m; L=diff(raw.c.bearing_x_m);
P=1e5; dof=zeros(2,1); F=zeros(n,1);
for g=1:2
    id=find(max(abs(raw.nodes-[x y(g) raw.c.deck_z_m]),[],2)<1e-7);
    assert(isscalar(id));dof(g)=6*(id-1)+3;
end
assert(all(ismember(dof,f)) && numel(unique(dof))==2);
F(dof)=-P/2;
K={nominal,combined};delta=zeros(2,1);
for i=1:2
    A=K{i}(f,f);u=zeros(n,1);u(f)=A\F(f);
    assert(norm(A*u(f)-F(f))/norm(F)<1e-7,'Midspan static solve failed.');
    delta(i)=-mean(u(dof));
end
assert(all(delta>0));
EI=P*L^3./(48*delta);
T=table(["Nominal";"Combined"],[1;p(3)],["Removed";"Removed"],...
    1e3*delta,EI/1e9,[false;true],'VariableNames',{'Model','SteelFactor',...
    'UpperFlangeSprings','Midspan_mm','EquivalentEI_GNm2','Table6_FE'});
writetable(T,fullfile(out,'StaticCheck.csv'));
end
