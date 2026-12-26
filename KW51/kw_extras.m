function kw_extras(root,mode)
%KW_EXTRAS Additional analyses and publication plots for KW51.
old=path; guard=onCleanup(@()path(old)); %#ok<NASGU>
addpath(fullfile(root,'extras'),'-begin');
g=fullfile(root,'results'); fig=fullfile(g,'figures');
study=fullfile(g,'sensitivity'); intervals=fullfile(study,'intervals');
layout=fullfile(g,'placement');
for d={fig,fullfile(fig,'editable'),study,layout}
    if ~isfolder(d{1}),mkdir(d{1});end
end
compute=strcmp(mode,'all');
kwmo_setup(fullfile(root,'data','model'));
fprintf('KW51 | Passage, boundary and bearing figures.\n');
copyfile(fullfile(root,'workflow','Fig02_workflow.pdf'),fullfile(fig,'Fig02_workflow.pdf'),'f');
plot_D1_native(root,fig);
kw51_review_plots(g,fig,true);
kw_load_decomposition(g,fig);
plot_kw51_signed_bearings_m0(g,fig);
if compute
    fprintf('KW51 | Full-span FE recovery and 2,528 held-out simulations.\n');
    kw_track_check(root,g,layout);
    kw51_fullfield_bank(root,g,layout);
    kw51_relative_output(root,g,layout);
    kw_layout_study(root,g,layout,false);
else
    kw_geometry(root,fig);
end
plot_KW51_layout_2x3(layout,fig);
if compute
    fprintf('KW51 | Temporal, prior and interval sensitivities.\n');
    kw_sens_prepare(g,study);
    kw_intervals(g,intervals);
    kw_interval_checks(g,intervals);
    fprintf('KW51 | Joint blueprint estimates.\n');
    BPjointE4(g,fullfile(study,'blueprint'));
    fprintf('KW51 | Dynamic mode counts and axle perturbations.\n');
    kw_sens_dynamics(root,g,study);
    kw_sens_compare(g,study);
    kw_sens_axles(g,study);
end
plot_KW51_E4_paper(g,study,fig);
plot_KW51_temporal_sensitivity_AR(intervals,fig);
end
