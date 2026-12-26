function samples=kw_preflight(data,cfg)
%KW_PREFLIGHT Check inputs without unpacking the train archives.
assert(usejava('jvm'),'KW51:Java','Start MATLAB with its standard Java runtime.');
model=fullfile(data,'model');
dep=fullfile(model,'dependencies');
official=fullfile(dep,'official_fe'); stabil=fullfile(dep,'Stabil');
required={fullfile(data,'traindata_202001.zip'), ...
    fullfile(official,'model_kw51.m'), fullfile(official,'xrail_2_P.m'), ...
    fullfile(stabil,'getdof.m'),fullfile(stabil,'asmkm.m'),fullfile(stabil,'tconstr.m')};
missing=required(~cellfun(@isfile,required));
if ~isfile(fullfile(data,'traindata_201912.zip')) && ...
        ~(isfile(fullfile(data,'traindata_201912_part1.zip')) && ...
          isfile(fullfile(data,'traindata_201912_part2.zip')))
    missing{end+1}=fullfile(data,'traindata_201912.zip');
end
if ~isfile(fullfile(official,'select_sensors.m')) && ...
        ~isfile(fullfile(official,'sensor_definition.mat'))
    missing{end+1}=fullfile(official,'select_sensors.m');
end
modalFiles = {fullfile(data,'modal_samples.csv'),fullfile(data,'trackedmodes.zip'), ...
    fullfile(data,'trackedmodes.mat'),fullfile(data,'trackedmodes','trackedmodes.mat')};
modalIndex=find(cellfun(@isfile,modalFiles),1);
if isempty(modalIndex)
    missing{end+1}=[modalFiles{2} ' or ' modalFiles{1}];
end
if ~isempty(missing)
    error('KW51:MissingData', ...
        'Supply these inputs before running KW51. See README.md.\n  %s', ...
        strjoin(missing,sprintf('\n  ')));
end
kwmo_setup(model);
assert(strcmpi(which('model_kw51'),fullfile(official,'model_kw51.m')) && ...
    strcmpi(which('asmkm'),fullfile(stabil,'asmkm.m')), ...
    'KW51:Path','An unrelated FE file shadows this case. Start from the KW51 folder.');
assert(nargin('model_kw51')==9,'KW51:Release','Expected the October 2025 nine-argument KW51 model.');
assert(exist('butter','file') && exist('tiedrank','file'),'KW51:Toolboxes', ...
    'Install Signal Processing Toolbox and Statistics and Machine Learning Toolbox.');
samples=kw_read_modal(modalFiles{modalIndex},cfg);
% Check the accelerated Newmark kernel against the direct recurrence.
t=(0:.0007:35)'; f=sin(t*[5 9 20 38 40 55]).*exp(-t/10);
w=[2 3 4 6 8 10]; z=.01*ones(1,6);
x=reference_step(f,.0007,w,z); y=kwmo_newmark(f,.0007,w,z);
err=norm(x-y,'fro')/norm(x,'fro');
assert(err<1e-8,'KW51:Integration','Newmark verification failed.');
fprintf('KW51 | Required files present. %d complete modal records. Newmark difference %.2g.\n', ...
    numel(samples.sample_ids),err);
end
