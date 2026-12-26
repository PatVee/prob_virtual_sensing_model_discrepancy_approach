function report=kw_benchmark
%KW_BENCHMARK Regenerate Table 4 from a completed KW51 core run.
root=fileparts(mfilename('fullpath')); g=fullfile(root,'results');
old=path; cleanup=onCleanup(@()path(old)); %#ok<NASGU>
addpath(fullfile(root,'src'),fullfile(root,'CS'),'-begin');
assert(isfile(fullfile(g,'prepared.mat')) && isfile(fullfile(g,'curves.csv')),...
    'KW51:MissingCore','Run kw_run(''core'') first.');
out=fullfile(g,'CS'); if ~isfolder(out),mkdir(out);end
fit_final_cs(out,g);
report=score_final_cs(out,g);
plot_final_cs(out);
end
