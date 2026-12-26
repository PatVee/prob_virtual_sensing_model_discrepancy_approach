function report=run_KW51_benchmark
%RUN_KW51_BENCHMARK Rebuild the core predictions and Table 4 from the data.
% For an existing core run, call kw_benchmark and check_table4 directly.
root=fileparts(mfilename('fullpath'));
old=path;cleanup=onCleanup(@()path(old)); %#ok<NASGU>
addpath(root,'-begin');
kw_run('core');
report=kw_benchmark;
check_table4;
end
