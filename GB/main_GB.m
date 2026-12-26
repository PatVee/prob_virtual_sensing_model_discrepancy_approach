% MAIN_GB  Reproduce the Garather Bach case study from the campaign files.
% Open this script and press Run. See README.md for data layout and options.
% To check the inputs first, run gb_run('check') in this folder.
% To redraw an existing analysis, run gb_run('plot').
run_garather_bach(fileparts(mfilename('fullpath')));

function run_garather_bach(root)
originalPath = path;
restore = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(root,'-begin');
gb_run('all');
end
