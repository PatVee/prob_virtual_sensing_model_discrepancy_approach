function varargout = kw4_model(varargin)
%KW4_MODEL Apply the paper's support conditions to the supplied KU Leuven FE.
% Make a private temporary variant of the October 2025 function. No file
% in data/ is changed and the third-party model is not distributed here.
assert(nargin==9 && varargin{6}==2 && varargin{3}==0, ...
    'KW51:Boundary','Four translating bearings require fixed=2 and kxx=0.');
official = which('model_kw51');
assert(~isempty(official),'Missing the KU Leuven FE function model_kw51.');
source = fileread(official);
folder = tempname;
mkdir(folder);
old = path;
cleanup = onCleanup(@()remove_variant(old,folder)); %#ok<NASGU>
% Branch 2 keeps the original element assembly and support kinematics.
% Only the final restraint rows are set by kw4_support_constraints.
source = replace_once(source,'=model_kw51(', '=kw51_four_translating(');
source = replace_once(source,'ismember(fixed,    [0 1])','ismember(fixed,    [0 1 2])');
source = replace_once(source, ...
    'Constr=[zeros(size(seldof)).'',ones(size(seldof)).'',seldof.''];', ...
    '[Constr,seldof]=kw4_support_constraints(fixed);');
pathOut = fullfile(folder,'kw51_four_translating.m');
fid = fopen(pathOut,'w','n','UTF-8');
assert(fid>=0,'Unable to create the temporary FE function.');
fprintf(fid,'%s',source);
assert(fclose(fid)==0,'Failed to write the temporary FE function.');
addpath(folder,'-begin'); rehash;
assert(strcmpi(which('kw51_four_translating'),pathOut),'Unexpected FE variant on path.');
[varargout{1:nargout}] = kw51_four_translating(varargin{:});
end

function txt = replace_once(txt,pattern,replacement)
assert(numel(strfind(txt,pattern))==1,'KW51:InputRelease', ...
    'Unexpected model_kw51.m format. Use the October 2025 model described in data/model/README.md.');
txt = strrep(txt,pattern,replacement);
end

function remove_variant(old,folder)
path(old);
if isfolder(folder), rmdir(folder,'s'); end
end
