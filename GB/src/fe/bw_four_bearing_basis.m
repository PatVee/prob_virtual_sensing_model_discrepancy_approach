function S = bw_four_bearing_basis(fe,strainScale,refs)
%BW_FOUR_BEARING_BASIS Quasi-static increments at four sliding bearings.
% Inputs are the full matrices and observation maps of a Bridge West assembly.
% No modal truncation, mass or train records enter this static solve. The
% nominal responses already contain the slides due to wheel loads. Add only
% deviations from those slides. No absolute motion can be recovered here.
%
% Physical order: BA near, BB near, BA far, BB far (increasing FE x).
% b_mm = Q * a_mm.  Columns describe far minus near, BB minus BA, and
% the difference in end-to-end extension between the two girders.
% S.Z{1} is microstrain/mm after the fixed strain scale. S.Z{2:3} give
% vertical displacement in mm/mm in the same FE order as the load bases.
% A common longitudinal translation is a null mode of these outputs.
if nargin < 3 || isempty(refs), refs = [1 4]; end
if nargin < 2 || isempty(strainScale), strainScale = 1; end
validateattributes(strainScale,{'double'},{'real','finite','scalar','positive'});
K = fe.K;
n = size(K,1);
assert(size(K,2)==n && n==6*size(fe.nodes,1),'Expected an unreduced FE matrix.');
x = double(fe.c.bearing_x_m(:));
y = double(fe.c.girder_y_m(:));
assert(numel(x)==2 && numel(y)==2 && x(1)<x(2),'Expected two bearing lines.');
p = [x([1 1 2 2]), y([1 2 1 2]), zeros(4,1)];
b = zeros(4,1);
for j = 1:4
    id = find(max(abs(fe.nodes-p(j,:)),[],2) < 1e-7);
    assert(isscalar(id),'Expected one bearing node at each lower flange centre.');
    b(j) = 6*(id-1)+1;
end
fixed = double(fe.fixed(:));
anchor = intersect(fixed,b);
transverseVertical = [b+2; b([1 3])+1];
assert(isequal(setdiff(fixed,b),sort(transverseVertical)), ...
    'Expected only the four vertical and two BA lateral constraints outside ux.');
assert(numel(anchor)<=1,'At least one longitudinal contrast is already restrained.');
assert(isequal(sort(double(fe.free(:))),setdiff((1:n)',fixed)),'Inconsistent FE free DOFs.');
Q = 0.5*[-1 -1 1; -1 1 -1; 1 -1 -1; 1 1 1];
B = setdiff((1:n)',[transverseVertical;b]);
% Unit kinematic lifts at the four ports. All unconstrained internal
% displacements, including bearing rotations, equilibrate without new loads.
L = zeros(n,4);
L(b,:) = eye(4);
rhs = full(-K(B,b));
L(B,:) = K(B,B) \ rhs;
U = L*Q;
R = K(b,:)*L;
r = zeros(n,1); r(1:6:end) = 1;
if ~isfield(fe,'observation_maps') || isempty(fe.observation_maps)
    maps = bw_lorenzen_observation_maps(fe);
else
    maps = fe.observation_maps;
end
C = maps.strain;
D = maps.displacement;
assert(size(C,2)==n && size(D,2)==n && mod(size(D,1),2)==0, ...
    'Use full strain and vertical observation matrices.');
validateattributes(refs,{'numeric'},{'vector','integer','positive','<=',size(C,1)});
assert(numel(unique(refs))==numel(refs),'Duplicate reference gauge.');
nStation = size(D,1)/2;
% One mm corresponds to 1e-3 m, so the strain factor is 1e6 * 1e-3.
S.Z = {1e3*strainScale*(C*U),D(1:nStation,:)*U,D(nStation+1:end,:)*U};
S.Q = Q;
S.refs = double(refs(:)).';
S.strain_scale = strainScale;
S.positions_FE_m = p;
S.ux_dofs = b;
S.order = {'BA_near','BB_near','BA_far','BB_far'};
S.output_units = {'microstrain/mm','mm/mm','mm/mm'};
S.constraint_modes = U;
S.contrast_stiffness_N_per_m = Q'*R*Q;
S.description = 'Quasi-static longitudinal slide increments about nominal FE motion';
% Check support releases independently of the observation rank. A static
% solve under balanced port forces gives the same incremental deformation,
% up to a common displacement, for a single temporary coordinate datum.
ch = struct;
ch.physical_ux_fix_count = numel(anchor);
freePort = ~ismember(b,anchor);
ch.nominal_contrast_rank = rank(Q(freePort,:));
ch.equilibrium_relative_error = norm(K(B,:)*L,'fro')/max(norm(rhs,'fro'),eps);
ch.rigid_stiffness_relative_error = norm(K*r,inf)/max(norm(K,inf),eps);
ch.rigid_field_relative_error = norm(sum(L,2)-r,inf);
ch.common_strain_microstrain_per_mm = 1e3*strainScale*norm(C*sum(L,2),inf);
ch.common_vertical_mm_per_mm = norm(D*sum(L,2),inf);
ch.reciprocity_relative_error = norm(R-R','fro')/max(norm(R,'fro'),eps);
ch.condensed_eigenvalues_N_per_m = eig((S.contrast_stiffness_N_per_m+S.contrast_stiffness_N_per_m')/2);
ch.port_stiffness_rank = rank(R,1e-8*norm(R,2));
% All original transverse and vertical constraints remain operative.
% Only the independent static check needs a temporary ux datum.
if isempty(anchor), anchor = b(1); end
F = setdiff((1:n)',[transverseVertical;anchor]);
force = zeros(n,3);
force(b,:) = R*Q;
V = zeros(n,3);
V(F,:) = K(F,F) \ force(F,:);
ch.release_check_relative_error = norm(V-r*mean(V(b,:),1)-U,'fro')/max(norm(U,'fro'),eps);
ch.force_balance_relative_error = norm(sum(force(b,:),1))/max(norm(force,'fro'),eps);
ch.reference_singular_values = svd(S.Z{1}(refs,:));
ch.reference_rank = rank(S.Z{1}(refs,:));
ch.reference_null_basis = null(S.Z{1}(refs,:));
ch.full_output_rank = rank([S.Z{1};S.Z{2};S.Z{3}]);
assert(ch.nominal_contrast_rank==3 && ch.port_stiffness_rank==3 && ...
    min(ch.condensed_eigenvalues_N_per_m)>0,'Longitudinal contrast release check failed.');
assert(ch.rigid_stiffness_relative_error<1e-8 && ch.rigid_field_relative_error<1e-5 && ...
    ch.common_strain_microstrain_per_mm<1e-4 && ch.common_vertical_mm_per_mm<1e-6, ...
    'A common longitudinal translation produces spurious response.');
assert(max([ch.equilibrium_relative_error, ch.reciprocity_relative_error, ...
    ch.release_check_relative_error, ch.force_balance_relative_error])<1e-5, ...
    'The independent support equilibrium check failed.');
S.checks = ch;
end
