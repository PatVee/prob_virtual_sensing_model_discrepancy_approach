function T=gb_update_comparison(mode)
% GB_UPDATE_COMPARISON  Compare nominal, mass, stiffness and joint FE models.
%   T=gb_update_comparison        Check the four FE fits from main_GB.
%   T=gb_update_comparison('fit') Refit only the FE models in a separate
%                                 folder using Stabil and shaker inputs.
% For the separate train sensitivity, use gb_update_train_comparison.
arguments
    mode (1,1) string {mustBeMember(mode,["plot","fit"])} = "plot"
end
root=fileparts(mfilename('fullpath'));
results=fullfile(root,'results');
dest=fullfile(results,'update_comparison');
if ~isfolder(dest),mkdir(dest);end
old=path; prev=rng;
cleanup=onCleanup(@()path(old)); %#ok<NASGU>
restore=onCleanup(@()rng(prev)); %#ok<NASGU>
addpath(genpath(fullfile(root,'src')),'-begin');
source=results;
if mode=="fit"
    stabil=fullfile(root,'data','Stabil');
    for fn=["ke_shell4.m","se_shell4.m","ke_beam.m"]
        assert(~isempty(dir(fullfile(stabil,'**',fn))),...
            'Place Stabil under GB/data/Stabil before fitting the FE models.');
    end
    addpath(genpath(stabil),'-begin');
    source=fullfile(dest,'refit');
    if ~isfolder(source),mkdir(source);end
    rng(20261223,'twister');
    GB_MK_fit(root,source);
end
assert(isfile(fullfile(source,'Shaker.csv')),...
    'Run main_GB first or use gb_update_comparison(''fit'') to run just the FE calibration.');
T=readtable(fullfile(source,'Shaker.csv'),'TextType','string');
names=["Original";"Mass";"Stiffness";"Combined"];
assert(isequal(T.Model,names),'Unexpected FE comparison table.');
cfg=jsondecode(fileread(fullfile(root,'config','physical_update.json')));
ens=bw_shaker_ensemble(fullfile(root,'shaker_informed'));
target=[ens.baseline.f1_Hz ens.baseline.f2_Hz];
T.ChangeK=zeros(height(T),1);T.ChangeM=T.ChangeK;
for k=1:4
    d=load(fullfile(source,names(k)+"_FE.mat"),'fe','p','model','idx','mac','target','obj');
    assert(d.model==names(k) && max(abs(d.target(:)-target(:)))<1e-8);
    assert(max(abs(d.p(:)'-T{k,{'Eta','Lambda','SteelFactor','SpringFactor'}}))<1e-8);
    f=reshape(d.fe.freq(d.idx),1,2);
    err=log(f./target);
    objective=cfg.objective_frequency_log_weight*sum(err.^2)+...
        cfg.objective_shape_weight*sum((1-d.mac(:)).^2);
    assert(abs(objective-d.obj)<1e-8 && abs(objective-T.Objective(k))<1e-8);
    assert(max(abs(f-T{k,{'Bending_Hz','Torsion_Hz'}}))<1e-8);
    assert(max(abs(d.mac(:)'-T{k,{'MAC_B','MAC_T'}}))<1e-8);
    if k==1, K=d.fe.K; M=d.fe.M; end
    T.ChangeK(k,1)=norm(d.fe.K-K,'fro')/norm(K,'fro');
    T.ChangeM(k,1)=norm(d.fe.M-M,'fro')/norm(M,'fro');
end
assert(T.ChangeK(2)<1e-10 && T.ChangeM(3)<1e-10,'Unexpected change to a fixed matrix.');
T.BendingError_pct=100*(T.Bending_Hz./T.Shaker_B_Hz-1);
T.TorsionError_pct=100*(T.Torsion_Hz./T.Shaker_T_Hz-1);
if mode=="fit",dest=source;end
writetable(T,fullfile(dest,'ModelComparison.csv'));
disp(T(:,{'Model','Bending_Hz','Torsion_Hz','MAC_B','MAC_T','Objective'}));
f=figure('Visible','off','Color','white','Units','points','Position',[10 10 610 244],...
    'DefaultAxesFontName','Arial','DefaultAxesFontSize',10);
closeMe=onCleanup(@()close(f)); %#ok<NASGU>
layout=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
values={[T.BendingError_pct T.TorsionError_pct],[T.MAC_B T.MAC_T]};
headings={'Frequency error relative to shaker (%)','Modal assurance criterion'};
for j=1:2
    ax=nexttile(layout); hold(ax,'on');
    a=plot(ax,values{j}(:,1),1:4,'o','MarkerSize',7,...
        'MarkerFaceColor',[.02 .35 .6],'Color',[.02 .35 .6]);
    b=plot(ax,values{j}(:,2),1:4,'d','MarkerSize',7,...
        'LineWidth',1.25,'Color',[.83 .29 .03]);
    if j==1,xline(ax,0,':','Color',[.32 .38 .44]);end
    set(ax,'YDir','reverse','YTick',1:4,'YTickLabel',...
        {'Nominal','Mass only','Stiffness only','Combined'},'YLim',[.5 4.5],...
        'XGrid','on','YGrid','on','GridAlpha',.16,'TickDir','out');
    xlabel(ax,headings{j});
end
lg=legend([a b],{'First bending','First torsion'},'Orientation','horizontal','Box','off');
lg.Layout.Tile='north';
exportgraphics(layout,fullfile(dest,'ModelComparison.pdf'),'ContentType','vector');
fprintf('FE model comparison written to %s\n',dest);
end
