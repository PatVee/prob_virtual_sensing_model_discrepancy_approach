function [Constr,restrained]=kw4_support_constraints(fixed)
% Actual restraints; a separate gauge removes common longitudinal translation.
% Both cases retain ALL FOUR vertical bearings and N1/N3 lateral restraints.
restrained=[1.02 1.03 2.03 3.02 3.03 4.03];
if fixed==0
 restrained=[restrained 1.01 2.01];
 Constr=[zeros(numel(restrained),1),ones(numel(restrained),1),restrained(:)];
elseif fixed==2
 Constr=zeros(numel(restrained)+1,9);
 Constr(1:numel(restrained),1:3)=[zeros(numel(restrained),1),ones(numel(restrained),1),restrained(:)];
 Constr(end,:)=[0 1 1.01 1 2.01 1 3.01 1 4.01];
else
 error('KW51:SupportCase','Expected fixed=0 (two-free) or 2 (four-free).');
end
end
