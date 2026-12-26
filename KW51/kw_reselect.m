function kw_reselect
%KW_RESELECT Repeat the layout search independently of the frozen positions.
root=fileparts(mfilename('fullpath'));g=fullfile(root,'results');
previous=path;state=rng;guard=onCleanup(@()restore(previous,state)); %#ok<NASGU>
addpath(fullfile(root,'src'),fullfile(root,'extras'),'-begin');
assert(isfile(fullfile(g,'scores.csv')),'Run kw_run(''core'') first.');
out=fullfile(g,'reselection');if ~isfolder(out),mkdir(out);end
kw51_fullfield_bank(root,g,out);
kw51_relative_output(root,g,out);
kw_layout_study(root,g,out,true);
fig=fullfile(out,'figures');if ~isfolder(fig),mkdir(fig);end
plot_KW51_layout_2x3(out,fig);
end

function restore(previous,state)
path(previous);rng(state);
end
