function gb_selftest()
% GB_SELFTEST  Exercise the included inputs and kernels before downloading data.
% This check needs base MATLAB and uses no campaign recordings or FE toolbox.
root=fileparts(mfilename('fullpath'));
p=path; cleanup=onCleanup(@()path(p)); %#ok<NASGU>
addpath(genpath(fullfile(root,'src')),'-begin');
input=@(name)jsondecode(fileread(fullfile(root,'config',name+".json")));
events=input("event_sets"); c=input("prediction_config");
prep=input("preprocessing_config"); sc=input("discrepancy_config");
assert(isequal(sc.axle_offsets_m,prep.axle_offsets_m));
assert(numel(unique(events.runs_2025))==24 && numel(unique(events.runs_2022))==12);
assert(isempty(intersect(c.reference_model_indices,c.target_model_indices)));
mesh=bw_lorenzen_mesh(input("model"));
assert(size(mesh.nodes,2)==3 && numel(mesh.fixed)==7);
assert(all(mesh.fixed>=1 & mesh.fixed<=6*size(mesh.nodes,1)));
sh=bw_shaker_ensemble(fullfile(root,'shaker_informed'));
for year=[2024 2025]
    for level=[5 7.5 10]
        rows=sh.states.year==year & sh.states.level_m_s2==level;
        assert(abs(sum(sh.states.weight(rows))-1/6)<1e-12);
    end
end
[t,exitTime]=bw4_gate(3.127,44.2,prep);
assert(all(t>=0 & t<=exitTime) && max(abs(diff(t)-1/prep.fs_output_Hz))<1e-12);
% A symmetric truncated independent Gaussian is centred at zero.
q=gtGibbs(eye(2),zeros(2,1),[-1;-1],[1;1],'Seed',37,'Burn',100,'Keep',2000);
assert(max(abs(q.mean))<.08 && max(abs(q.samples),[],'all')<=1);
% We use a synthetic symmetric perturbation to check conditional moments.
a=ones(2,4,3,8);a(1,:,:,:)=-1;
comp=struct('name','test','delta_basis',{{a,a,a}},'weights',[.5;.5]);
D=bw_joint_discrepancy_weighted(comp,ones(1,8),[1 2],c);
assert(all(D.mean{1}==0,'all') && all(D.reference_covariance==64,'all'));
assert(all(D.conditional_variance{1}>0,'all'));
fprintf('GB self-test passed for mesh, shaker states, timing, Gibbs draws and conditional moments.\n');
end
