function B = kwmo_build_modal_bank(modelRoot,outputFile,nModes)
%KWMO_BUILD_MODAL_BANK Assemble influence functions from the KU Leuven FE.
% No numerical bank from a previous experiment is read.
if nargin < 3, nModes = 50; end
root = kwmo_setup(modelRoot);
old = pwd; clean = onCleanup(@()cd(old)); %#ok<NASGU>
cd(kw_fe_folder(root));
S = load('sensor_definition.mat');
B.xgrid = (-5:0.5:121.5)';
B.labels = {'sgBD1011A','sgBD1415A','sgBD2728A','sgBD1718C','sgBD2324C','dABLA','dABLC'};
B.parameter = [1 1 1];
B.common_translation_removed = 0;
B.blueprint_fixed = 0;
B.leuven_kxx_N_m = 0;
B.boundary_description = 'Brussels restrained, both Leuven bearings longitudinally free';
B.support_force_names = {'Leuven_A_longitudinal','Leuven_C_longitudinal'};
[ok,ix] = ismember(B.labels(1:5),S.labels_s);
assert(all(ok) && isequal(S.labels_d(:),reshape(B.labels(6:7),[],1)), ...
    'KW51:SensorDefinition','Expected five girder gauges and dABLA, dABLC in that order.');
H = [S.Ss(ix,:)*1e6; S.Sd*1e3];
[K,M,T] = model_kw51(1,1,0,1,1,0,0,1,[]);
K = (K+K')/2; M = (M+M')/2;
[phi,omega,checks] = kwmo_solve_modes(K,M,nModes);
B.frequency_Hz = omega(:)/(2*pi);
B.output_modes = full(H*T*phi);
B.sensor_modes = full(S.Sa*T*phi);
B.sensor_mode_labels = S.labels_a;
names = fieldnames(checks);
for j = 1:numel(names), B.(names{j}) = checks.(names{j}); end
B.modal_force0 = zeros(numel(B.xgrid),nModes,2);
B.modal_force2 = B.modal_force0;
Z = K\(T.'*H.'); Q = Z.'*T.';
B.G = full(Q*S.Sd.');
B.compliance_m_per_N = B.G(6:7,:)/1000;
B.H0 = zeros(numel(B.xgrid),7,2); B.H2 = B.H0;
for tr = 1:2
    track = char('A'+tr-1);
    % Split the unit-axle response into constant and speed-squared terms.
    P0 = xrail_2_P(track,B.xgrid,1,zeros(size(B.xgrid)));
    P30 = xrail_2_P(track,B.xgrid,1,30*ones(size(B.xgrid)));
    P2 = (P30-P0)/900;
    B.modal_force0(:,:,tr) = full(phi.'*T.'*P0).';
    B.modal_force2(:,:,tr) = full(phi.'*T.'*P2).';
    B.H0(:,:,tr) = full((Q*P0).');
    B.H2(:,:,tr) = full((Q*P2).');
end
assert(all(isfinite(B.H0),'all') && all(isfinite(B.H2),'all') && ...
    all(isfinite(B.G),'all'),'Invalid static influence functions.');
B.note = 'Reassembled static maps. Mass-normalised modes at nominal FE properties.';
kwpe_save_mat(outputFile,B);
fprintf('Blueprint FE: %d modes, orthogonality error %.3g, eigen residual %.3g.\n', ...
    nModes,B.mass_orthogonality_error,B.eigen_residual);
end
