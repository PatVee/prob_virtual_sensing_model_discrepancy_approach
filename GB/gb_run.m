function cfg = gb_run(mode)
% GB_RUN  Run the Garather Bach bridge analysis.
%   gb_run('check')   Inspect the input inventory without creating results.
%   gb_run('all')     Develop on 2022, predict 2025, score and draw figures.
%   gb_run('plot')    Draw the figures again from this copy's own results.
arguments
    mode (1,1) string {mustBeMember(mode,["check","all","plot"])} = "all"
end
cfg.root = fileparts(mfilename('fullpath'));
cfg.src = fullfile(cfg.root,'src');
cfg.plots = fullfile(cfg.root,'plots');
cfg.data = fullfile(cfg.root,'data');
cfg.results = fullfile(cfg.root,'results');
cfg.figures = fullfile(cfg.results,'figures');

% Resolve private analysis functions before anything already on the path.
oldPath = path;
oldState = rng;
restorePath = onCleanup(@() path(oldPath)); %#ok<NASGU>
restoreState = onCleanup(@() rng(oldState)); %#ok<NASGU>
addpath(genpath(cfg.src),cfg.plots,'-begin');

if mode ~= "plot"
    cfg = gb_preflight(cfg);
    if mode == "check", return, end
    rng(20261223,'twister');
    if ~isfolder(cfg.results), mkdir(cfg.results); end
    gb_analysis(cfg);
elseif ~isfolder(cfg.results)
    error('GB:MissingResults','Run main_GB before requesting plots.');
end
if ~isfolder(cfg.figures), mkdir(cfg.figures); end
gb_figures(cfg);
fprintf('Garather Bach results are in %s\n',cfg.results);
end
