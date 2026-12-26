function folder = kw_fe_folder(model)
%KW_FE_FOLDER Build official sensor and load maps in a writable results folder.
% The KU Leuven routines write MAT files in the current folder. Run them
% outside data/ and remove only the figures opened while they execute.
caseRoot = fileparts(fileparts(model));
folder = fullfile(caseRoot,'results','FE');
if ~isfolder(folder), mkdir(folder); end
if isfile(fullfile(folder,'sensor_definition.mat')) && ...
        isfile(fullfile(folder,'plate_areas.mat'))
    return
end
orig = fullfile(model,'dependencies','official_fe');
old = pwd;
oldPath = path;
oldVisibility = get(groot,'DefaultFigureVisible');
figures = findall(groot,'Type','figure');
cleanup = onCleanup(@()restore(old,oldPath,oldVisibility,figures)); %#ok<NASGU>
set(groot,'DefaultFigureVisible','off');
addpath(fullfile(fileparts(mfilename('fullpath')),'fe_setup'),'-begin');
cd(folder);
if isfile(fullfile(orig,'select_sensors.m'))
    select_sensors;
else
    % Existing installations can supply the sensor map from this release.
    copyfile(fullfile(orig,'sensor_definition.mat'),folder);
    if isfile(fullfile(orig,'plate_areas.mat'))
        copyfile(fullfile(orig,'plate_areas.mat'),folder);
    end
end
if ~isfile('plate_areas.mat')
    % The first axle call builds the plate areas used by every load map.
    xrail_2_P('A',50,1,0);
end
assert(isfile('sensor_definition.mat') && isfile('plate_areas.mat'), ...
    'KW51:FEInputs','Could not initialise the official FE sensor and load maps.');
end

function restore(old,oldPath,oldVisibility,figures)
current = findall(groot,'Type','figure');
delete(current(~ismember(current,figures)));
set(groot,'DefaultFigureVisible',oldVisibility);
cd(old);
path(oldPath);
end
