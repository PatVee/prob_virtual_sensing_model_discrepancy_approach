function root = kwmo_setup(root)
[ok, info] = fileattrib(root);
assert(logical(ok), 'Cannot locate the supplied KW51 finite element model.');
root = info.Name;
addpath(genpath(fullfile(root, 'dependencies', 'Stabil')));
addpath(fullfile(root, 'dependencies', 'official_fe'));
end
