function plot_KW51_E4_paper(frozen,study,out)
% Figures 10, 11 and 12 from the native sample predictions.
dyn=fullfile(study,'dynamic');
if ~isfolder(fullfile(out,'editable')), mkdir(fullfile(out,'editable')); end
scores=readtable(fullfile(dyn,'scores_E1_E4.csv'),'TextType','string');
summary=readtable(fullfile(dyn,'comparison.csv'),'TextType','string');
targets=["sgBD1718C","sgBD2324C"]; modes=[0 6 12 25 50 100];
v=nan(6,2,4);
for i=1:6
    for j=1:2
        r=scores(scores.N==modes(i) & scores.target==targets(j),:);
        assert(isequal(sort(r.role),["E1";"E2";"E3";"E4"]));
        v(i,j,:)=[100*median(r.nrmse),mean(r.coverage),median(r.meanChange),median(r.covChange)];
        s=summary(summary.N==modes(i) & summary.target==targets(j),:); assert(height(s)==1);
        expected=[s.new_error,s.new_coverage,s.new_diff,s.new_cov]; got=reshape(v(i,j,:),1,[]);
        assert(isequal(isnan(got),isnan(expected)) && all(abs(got(isfinite(got))-expected(isfinite(got)))<1e-7));
    end
end
mode_figure(v,targets,out);
example_figure(scores,dyn,frozen,out);
coverage_figure(study,out,targets);
end

function mode_figure(v,targets,out)
W=510; H=198;
[f,frame]=page(W,H,'KW51 | Mode-count sensitivity');
finish=onCleanup(@()close(f));
f.UserData=struct('values',v,'targets',targets,'nModes',[0 6 12 25 50 100]);
left=[24 154 281 408]; pw=96;
heads={'A   Strain error','B   Interval coverage','C   Prediction change','D   Cross-covariance'};
units={'Median NRMSE (%)','Mean coverage (%)','RMS (% of range)','Relative change (%)'};
limits={[4 8],[94.5 100.4],[0 1.9],[0 70]};
ticks={4:8,95:100,0:.5:1.5,0:20:60};
colors=[0 99 159; 187 70 12]/255; symbols={'o','s'}; styles={'-','--'};
series=gobjects(1,2);
for k=1:4
    x=left(k)+pw/2;
    h=text(frame,x,H-28,heads{k},'FontWeight','bold','FontSize',10.6);
    assert(h.Extent(1)>0 && sum(h.Extent([1 3]))<W);
    text(frame,x,H-41,units{k},'FontSize',10.1);
    a=panel(f,[left(k) 56 pw 86]);
    a.Tag=char('A'+k-1); a.YLim=limits{k}; a.YTick=ticks{k};
    if k<=2
        a.XLim=[.52 6.55]; a.XTick=1:6; a.XTickLabel={'QS','6','12','25','50','100'};
        a.XTickLabelRotation=0;
        xline(a,1.50,'-','Color',[.77 .77 .77],'LineWidth',.6,'HandleVisibility','off');
        if k==2
            yline(a,95,':','Color',[.3 .3 .3],'LineWidth',1.25,'HandleVisibility','off');
        end
        for j=1:2
            plot(a,1,v(1,j,k),'LineStyle','none','Marker',symbols{j},'MarkerSize',5.7, ...
                'MarkerEdgeColor',colors(j,:),'MarkerFaceColor',colors(j,:),'Tag','QS');
            series(j)=plot(a,2:6,v(2:6,j,k),'LineStyle',styles{j},'Marker',symbols{j}, ...
                'LineWidth',1.35,'MarkerSize',5,'Color',colors(j,:), ...
                'MarkerFaceColor','white','Tag',char(targets(j)));
        end
        if k==1, legendAx=a; key=series; end
    else
        a.XLim=[.65 4.35]; a.XTick=1:4;
        a.XTickLabel=cellstr(["6","12","25","50"]+string(char(8211))+["12","25","50","100"]);
        a.XTickLabelRotation=37;
        for j=1:2
            plot(a,1:4,v(3:6,j,k),'LineStyle',styles{j},'Marker',symbols{j},'MarkerSize',5, ...
                'Color',colors(j,:),'MarkerFaceColor','white','LineWidth',1.35,'Tag',char(targets(j)));
        end
    end
    d=v(:,:,k); d=d(isfinite(d));
    assert(min(d)>=a.YLim(1) && max(d)<=a.YLim(2));
end
text(frame,137,27,'Baseline or dynamic mode count','FontSize',10.5);
text(frame,392,10,'Increase in dynamic mode count','FontSize',10.5);
text(frame,137,10,'QS = quasi-static baseline','FontSize',10);
keyline(legendAx,key,cellstr(targets),W,H,10.5,137);
line(frame,[311 334],[H-10 H-10],'Color',[.30 .30 .30],'LineStyle',':','LineWidth',1.3);
text(frame,339,H-10,'Nominal 95% coverage','HorizontalAlignment','left','FontSize',10.5);
writeout(f,out,'Fig10_dynamic_modes');
end

function example_figure(scores,dyn,frozen,out)
events=[2,1]; axles=[12,24]; tracks=["A","B"]; target="sgBD1718C"; levels=[0,6,100];
clr = [0 99 159; 187 70 12; 0 128 97]/255;
styles = {'-','--',':'}; lineWidths = [1.30 1.35 1.65];
a=load(fullfile(frozen,'prepared.mat'),'P','evalIdx');
w=readtable(fullfile(frozen,'curves.csv'),'TextType','string');
for k=1:2
    event="E"+events(k); p=a.P{a.evalIdx(events(k))}; id=string(p.id);
    ref=w(w.model=="Four" & w.event==event & w.target==target,:);
    assert(string(p.track)==tracks(k) && height(ref)>0);
    t=ref.time_s; truth=ref.measured; mask=true(size(t)); means=nan(numel(t),3);
    for j=1:3
        f=load(fullfile(dyn,event+"_N"+levels(j)+".mat"),'hist','histClock','id','role');
        assert(f.role==event && string(f.id)==id);
        [d,ix]=min(abs(t+p.kin(2)-f.histClock{1}(:)'),[],2);
        assert(all(d<1e-7) && numel(unique(ix))==height(ref));
        means(:,j)=f.hist{1}(ix,1);
        r=scores(scores.id==id & scores.target==target & scores.N==levels(j),:);
        assert(height(r)==1 && abs(sqrt(mean((means(:,j)-truth).^2))-r.rmse)<1e-7);
    end
    assert(max(abs(means(:,1)-ref.full))<1e-6);
    residual=means-truth;
    obs(k)=struct('time',t,'mask',mask,'measured',truth,'means',means, ...
        'error',residual,'id',id,'track',tracks(k),'gauge',target); %#ok<AGROW>
end
W=510; H=185;
[f,frame]=page(W,H,'KW51 | Synchronous strain histories and errors');
finish=onCleanup(@()close(f));
f.UserData=obs;
x=[26 151 281 406]; pw=97;
keys=gobjects(1,4);
axs=gobjects(2,2);
for k=1:2
    a=obs(k); t=a.time; mask=a.mask;
    center=(x(2*k-1)+x(2*k)+pw)/2;
    text(frame,center,H-10,"E"+events(k)+"   |   Track "+tracks(k)+"   |   "+string(axles(k))+" axles", ...
        'FontSize',11,'FontWeight','bold');
    line(frame,[7 248]+255*(k-1),[H-19 H-19],'Color',[.63 .65 .67],'LineWidth',.5);
    for j=1:2
        idx=(k-1)*2+j; u=panel(f,[x(idx) 53 pw 94]);
        axs(k,j)=u; u.Tag=sprintf('Track%s_%d',tracks(k),j);
        if j==1
            header='Strain (\mu\epsilon)'; y=a.means;
            keys(1)=plot(u,t,a.measured,'-','Color',[27 32 37]/255, ...
                'LineWidth',1.65,'Tag','Measured');legendAx=u;
        else
            header='Error (\mu\epsilon)'; y=a.error;
            yline(u,0,'-','Color',[.58 .60 .62],'LineWidth',.65,'HandleVisibility','off');
        end
        text(frame,x(idx)+pw/2,H-29,header,'FontWeight','bold','FontSize',10.5,'Interpreter','tex');
        for z=1:3
            q=plot(u,t,y(:,z),styles{z},'Color',clr(z,:),'LineWidth',lineWidths(z), ...
                'Tag',sprintf('N%d',levels(z)));
            if j==1,keys(z+1)=q;end
        end
        u.XLim=[min(t(mask)) max(t(mask))];
        step=2; if diff(u.XLim)>10,step=3;end
        u.XTick=step*ceil(u.XLim(1)/step):step:step*floor(u.XLim(2)/step);
        u.XTickLabelRotation=0;
    end
end
for j=1:2
    lo=min([axs(1,j).YLim(1),axs(2,j).YLim(1)]);
    hi=max([axs(1,j).YLim(2),axs(2,j).YLim(2)]);
    if j==2, hi=ceil(max(abs([lo hi])))+1;lo=-hi; else,hi=hi+0.08*(hi-lo);lo=lo-0.04*(hi-lo);end
    set(axs(:,j),'YLim',[lo hi]);
end
text(frame,W/2,28,'Passage time (s)   |   sgBD1718C   |   Error = predicted minus measured strain', ...
    'FontSize',10.3);
keyline(legendAx,keys,{'Measured','Quasi-static','Dynamic 6','Dynamic 100'},W,20,10.5,W/2);
writeout(f,out,'Fig11_dynamic_histories');
end

function [f,frame]=page(W,H,name)
f=figure('Visible','off','Color','white','Name',name,'NumberTitle','off', ...
    'Units','points','Position',[25 25 W H],'PaperUnits','points','PaperSize',[W H], ...
    'PaperPosition',[0 0 W H],'InvertHardcopy','off','MenuBar','none','ToolBar','none');
frame=axes(f,'Units','normalized','Position',[0 0 1 1],'Visible','off', ...
    'XLim',[0 W],'YLim',[0 H],'NextPlot','add','DefaultTextFontName','Arial', ...
    'DefaultTextInterpreter','none','DefaultTextHorizontalAlignment','center');
end

function a=panel(f,pos)
a=axes(f,'Units','points','Position',pos,'NextPlot','add','TickDir','out', ...
    'TickLength',[.02 .02],'LineWidth',.6,'FontName','Arial','FontSize',10, ...
    'XColor',[.17 .17 .17],'YColor',[.17 .17 .17],'Box','off', ...
    'XGrid','on','YGrid','on','GridColor',[0 0 0],'GridAlpha',.15);
end

function keyline(ax,h,names,W,H,fs,xc)
lg=legend(ax,h,names,'Orientation','horizontal','Interpreter','none','Box','off', ...
    'FontName','Arial','NumColumns',numel(names),'FontSize',fs);
lg.ItemTokenSize=[20 10];drawnow;lg.Units='points';p=lg.Position;
lg.Position=[xc-p(3)/2 H-10-p(4)/2 p(3:4)];
assert(lg.Position(1)>0 && xc+p(3)/2<W && p(4)<=20);
end

function writeout(f,out,stem)
drawnow;
print(f,fullfile(out,[stem '.pdf']),'-dpdf','-vector');
savefig(f,fullfile(out,'editable',[stem '.fig']),'compact');
fprintf('%s: verified against the E1-E4 sensitivity results.\n',stem);
end


function coverage_figure(study,out,targets)
B=readtable(fullfile(study,'blueprint','blueprint_comparison.csv'),'TextType','string');
B=B(B.set=="E1-E4",:);
R=readtable(fullfile(study,'intervals','comparison.csv'),'TextType','string');
channels=[targets "dABLA" "dABLC"]; M=["fixed_prior","joint_modal"];
settings=["prior_50kN","prior_200kN","uniform_prior","half_ref_noise","double_ref_noise"];
blue=zeros(2); delta=zeros(4,5);
for i=1:4
    if i<=2
        for j=1:2
            r=B(B.target==channels(i) & B.method==M(j),:);
            assert(height(r)==1 && r.count==4); blue(i,j)=r.coveragePct;
        end
    end
    base=R.coverage4(R.target==channels(i) & R.setting=="primary");
    for j=1:5
        r=R(R.target==channels(i) & R.setting==settings(j),:);
        assert(height(r)==1 && abs(r.coverage4-base-r.delta4)<1e-6);
        delta(i,j)=r.delta4;
    end
end
W=510; H=187;
[f,frame]=page(W,H,'KW51 | Prediction interval sensitivity');
finish=onCleanup(@()close(f));
f.UserData=struct('targets',channels,'blueprint',blue,'changes',delta,'settings',settings);
col=[0 99 159;187 70 12;0 128 97]/255;
text(frame,81,H-10,'A   Blueprint model','FontSize',11,'FontWeight','bold');
text(frame,274,H-10,'B   Bogie-load prior','FontSize',11,'FontWeight','bold');
text(frame,435,H-10,'C   Reference noise','FontSize',11,'FontWeight','bold');
a=panel(f,[22 40 125 106]); a.YLim=[0 25];a.YTick=0:5:25;
a.XLim=[.5 2.5]; a.XTick=1:2; a.XTickLabel=cellstr(targets);a.XTickLabelRotation=0;
b=bar(a,1:2,blue,0.90,'grouped','EdgeColor','none');
for j=1:2
    b(j).FaceColor=col(j,:);
    text(a,b(j).XEndPoints,b(j).YEndPoints+1.45,compose('%.1f',blue(:,j)),'HorizontalAlignment','center','FontSize',10);
end
keyline(a,b,{'Load prior','Joint'},W,H-17,10,82);
text(frame,84,9,'Mean coverage (%)','FontSize',10.5);
markers={'o','s','^'};
for k=1:2
    if k==1
        pos=[219 40 118 106]; ids=1:3; xl=[-2.15 2.15]; xt=-2:2;
        names={'50 kN','200 kN','Uniform'}; xc=274;
    else
        pos=[368 40 133 106]; ids=4:5; xl=[-18.5 6.5]; xt=-15:5:5;
        names={'Half SD','Double SD'}; xc=435;
    end
    ax=panel(f,pos);ax.XLim=xl;ax.XTick=xt;ax.YLim=[.5 4.5];ax.YDir='reverse';ax.YTick=1:4;
    if k==1,ax.YTickLabel=cellstr([targets "Leuven A" "Leuven C"]);else,ax.YTickLabel={};end
    xline(ax,0,'-','Color',[.42 .42 .42],'LineWidth',.8,'HandleVisibility','off');
    h=gobjects(1,numel(ids));
    for j=1:numel(ids)
        y=(1:4)'+.265*(j-(1+numel(ids))/2);
        x=delta(:,ids(j));assert(all(x>xl(1) & x<xl(2)));
        for i=1:4
            line(ax,[0 x(i)],[y(i) y(i)],'Color',col(j,:),'LineWidth',1.2,'HandleVisibility','off');
        end
        h(j)=plot(ax,x,y,'LineStyle','none','Marker',markers{j},'MarkerSize',5,'MarkerFaceColor',col(j,:),'Color',col(j,:));
    end
    lg=legend(ax,h,names,'Box','off','Orientation','horizontal','NumColumns',numel(ids),'FontSize',9.5,'FontName','Arial');
    lg.ItemTokenSize=[9 9];drawnow;lg.Units='points';p=lg.Position;
    lg.Position=[xc-p(3)/2 H-27-p(4)/2 p(3:4)];ax.Position=pos;
end
text(frame,355,9,'Change in mean coverage (percentage points)','FontSize',10.5);
writeout(f,out,'Fig12_coverage');
end
