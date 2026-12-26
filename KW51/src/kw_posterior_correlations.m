function stats = kw_posterior_correlations(A,L,sx,V,nBogie,active)
%KW_POSTERIOR_CORRELATIONS Maximum absolute correlations in Table 2.
% At all reference likelihood times G=A*A' is the prior modal covariance.
% Condition on all observations but report modal correlations only inside
% the crossing. V includes the bounded bogie posterior and its dependence
% with the movement and restraint coefficients.
loads = 1:nBogie;
motion = (nBogie+1):(size(V,1)-3);
restraint = (size(V,1)-2):size(V,1);
assert(ismember(numel(motion),[10 20]) && all(diag(V)>0));
rho = V./sqrt(diag(V)*diag(V)');
sel = find(repelem(active(:),3));
cross = A(sel,:)*A';
K = cross*sx;
base = sum(A(sel,:).^2,2)-sum((cross/L').^2,2);
variance = base + sum((K*V).*K,2);
assert(all(variance>0),'Nonpositive variance in reference modal discrepancy.');
rhoModal = -(K*V)./sqrt(variance*diag(V)');
peak = @(x) max(abs(x),[],'all');
stats = [peak(rho(loads,motion)), peak(rho(loads,restraint)), ...
    peak(rhoModal(:,loads)), peak(rhoModal(:,motion)), peak(rhoModal(:,restraint))];
assert(all(isfinite(stats)) && all(stats<=1+1e-8),'Invalid posterior correlation.');
end
