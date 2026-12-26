function gb_figures(cfg)
% GB_FIGURES  Draw the GB model and results from one completed analysis.
% Figure 15 is a workflow diagram typeset in the manuscript.
inputs = ["Combined_FE.mat","Laser.mat","comparison.mat","GB23_Modes.csv","Weighing2025.mat"];
for file=inputs
    assert(isfile(fullfile(cfg.results,file)),...
        'Missing %s. Run the full GB analysis before redrawing the figures.',file);
end
if ~isfolder(cfg.figures),mkdir(cfg.figures);end
copyfile(fullfile(cfg.root,'workflow','Fig15_workflow.pdf'),fullfile(cfg.figures,'GB_Fig15_workflow.pdf'),'f');
gb_fig14(cfg);
d=load(fullfile(cfg.results,'Combined_FE.mat'),'fe','idx','mac');
modes=gb_modal_comparison(cfg,d);
gb_fig16(d,modes,cfg.figures);
gb_fig16(d,modes,cfg.figures,true);
gb_fig17(cfg);
[R,S]=gb_plot_records(cfg);
gb_fig18(R,cfg.figures);
gb_fig19(S,cfg.figures);
gb_fig20(cfg);
names=["14_Gauges","16_ShakerModes","16_PeakScale","17_Comparison","18_Comparison",...
    "19_Run04","20_BA","20_BB"];
for name=names
    file=fullfile(cfg.figures,"GB_Fig"+name+".pdf");
    info=dir(file);
    assert(isscalar(info) && info.bytes>0,'Missing GB figure %s.',file);
end
fprintf('GB figures saved in %s\n',cfg.figures);
end
