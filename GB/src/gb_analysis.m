function gb_analysis(cfg)
% Analyse the data in this folder only, always refitting from the inputs.
addpath(genpath(cfg.stabil),'-begin');
A=cfg.A;
save(fullfile(cfg.results,'Archive.mat'),'A','-v7');
fprintf('\n1/5  Constructing the FE model and fitting it to shaker data\n');
ens=bw_shaker_ensemble(fullfile(cfg.root,'shaker_informed'));
writetable(ens.states,fullfile(cfg.results,'ShakerStates.csv'));
GB_MK_fit(cfg.root,cfg.results);

fprintf('\n2/5  Preparing the 36 rail and reference-strain records\n');
gb_references(cfg);
fprintf('\n3/5  Developing both support models from 2022 trains only\n');
two=fullfile(cfg.results,'Two'); three=fullfile(cfg.results,'Three');
if ~isfolder(two),mkdir(two);end
if ~isfolder(three),mkdir(three);end
gb_develop(cfg,2,two);
gb_develop(cfg,3,three);
fprintf('\n4/5  Inferring loads and predicting 2025 responses\n');
gtRun(cfg.results,two,cfg.counts,1:numel(cfg.ev));
gtRun(cfg.results,three,cfg.counts,1:numel(cfg.ev));

% The withheld strains, laser data and validation weighing enter only now.
fprintf('\n5/5  Scoring 2025 targets and comparing paired fits\n');
gb_assess(cfg);
end
