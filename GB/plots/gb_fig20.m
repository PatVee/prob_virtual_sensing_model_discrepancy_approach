function gb_fig20(cfg)
% GB_FIG20  Compare each 79-mode fit at the same laser timestamps.
% All stations enter the RMSE. The plots illustrate only the station on
% each girder that is closest to the centre of the bearing span.
data = load(fullfile(cfg.results,'Laser.mat'),'L');
L = data.L;
folders = ["Two","Three"];
ids = ["2025_run04","2025_run12","2025_run22"];
girders = ["BA","BB"];
panels=cell(2,3);
T=table;
for h=1:2
    path = fullfile(cfg.results,folders(h));
    m=load(fullfile(path,'M079.mat'),'F');
    [x,ord]=sort(m.F.x(:));
    for i=1:numel(L)
        a=L(i); id=a.event; g=a.target; t=a.t(:); xx=a.x(:);
        f=load(fullfile(path,'predictions','M079',id+".mat"),'t','P','id');
        assert(string(f.id)==id && f.P{1}.modalCorrection);
        Y=f.P{1}.("disp_"+g+"_mean");
        X=interp1(x,eye(numel(x)),xx);
        prediction=interp1(f.t(:),Y(:,ord),t)*X';
        good=all(isfinite(a.clock)&isfinite(a.aligned),2);
        assert(nnz(good)>2 && all(isfinite(prediction),'all'));
        [~,mid]=min(abs(xx-mean(x)));
        raw=sqrt(mean((prediction(good,:)-a.clock(good,:)).^2,'all'));
        sync=sqrt(mean((prediction(good,:)-a.aligned(good,:)).^2,'all'));
        T=[T;table(id,g,h+1,nnz(good),numel(t),numel(xx),xx(mid),raw,sync,...
            'VariableNames',{'Event','Girder','Bearings','CommonSamples','GateSamples',...
            'Stations','Midspan_m','Clock_RMSE_mm','Aligned_RMSE_mm'})]; %#ok<AGROW>
        r=find(girders==g); c=find(ids==id);
        if ~isempty(c)
            if h==1
                panels{r,c}=struct('x',xx(mid),'t',t,'y',a.aligned(:,mid),'m',nan(numel(t),2));
            end
            panels{r,c}.m(:,h)=prediction(:,mid);
        end
    end
end
writetable(T,fullfile(cfg.results,'GB23_Synchronous.csv'));
for h=2:3
    b=T(T.Bearings==h,:);
    fprintf('%d bearings, %d synchronous records. Mean RMSE %.4f mm before and %.4f mm after alignment.\n',...
        h,height(b),mean(b.Clock_RMSE_mm),mean(b.Aligned_RMSE_mm));
end
for g=girders
    pair=T(T.Girder==g,:);
    two=pair(pair.Bearings==2,:); three=pair(pair.Bearings==3,:);
    assert(isequal(two.Event,three.Event));
    fprintf('%s. Two bearings lower RMSE in %d of %d, three bearings in %d.\n',...
        g,nnz(two.Aligned_RMSE_mm<three.Aligned_RMSE_mm),height(two),...
        nnz(three.Aligned_RMSE_mm<two.Aligned_RMSE_mm));
end
for j=1:2
    draw_panel(cfg.figures,girders(j),ids,panels(j,:));
end
end

function draw_panel(out,g,ids,q)
assert(~any(cellfun(@isempty,q)),'Missing selected passage for %s.',g);
W=464; H=176;
ink=[.08 .11 .16]; orange=[.82 .30 .025]; blue=[.015 .34 .61];
f=figure('Visible','off','Color','w','Units','points','Position',[30 30 W H],...
    'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H],...
    'PaperPositionMode','manual','Renderer','painters','InvertHardcopy','off',...
    'DefaultAxesFontName','Arial','DefaultTextFontName','Arial',...
    'DefaultAxesFontSize',9.4,'DefaultTextFontSize',9.5);
closeMe=onCleanup(@()close(f)); %#ok<NASGU>
page=axes('Parent',f,'Units','normalized','Position',[0 0 1 1],...
    'XLim',[0 W],'YLim',[0 H],'Visible','off','NextPlot','add',...
    'DefaultTextInterpreter','none','DefaultTextColor',ink);
key(page,31,H-10,'Laser measurement',ink,'-');
key(page,176,H-10,'Two-bearing model',orange,'--');
key(page,317,H-10,'Three-bearing model',blue,'-.');
line(page,[8 W-8],[1 1]*(H-20),'Color',[.6 .69 .78],'LineWidth',.5);
position=cellfun(@(v)v.x,q);
sameStation=all(round(position,2)==round(position(1),2));
label=char(g);
if sameStation, label=sprintf('%s   |   x = %.2f m',char(g),position(1)); end
text(page,9,83,label,...
    'Rotation',90,'FontWeight','bold','HorizontalAlignment','center');
text(page,22,83,'Deflection (mm)','Rotation',90,'HorizontalAlignment','center');
lo=-10; hi=5;
for k=1:3
    v=[q{k}.m q{k}.y]; lo=min(lo,min(v,[],'all')); hi=max(hi,max(v,[],'all'));
end
lim=[lo-.35 hi+.35]; ticks=(2*ceil(lo/2)):2:hi;
for k=1:3
    a=q{k}; x0=48+(k-1)*138;
    heading="Run "+extractAfter(ids(k),"_run");
    if ~sameStation, heading=heading+sprintf('  (%.2f m)',a.x); end
    text(page,x0+62,H-30,heading,'HorizontalAlignment','center','FontWeight','bold');
    text(page,x0+62,7,'Time from entry (s)','HorizontalAlignment','center');
    ax=axes('Parent',f,'Units','points','Position',[x0 31 123 H-71],...
        'Color','w','TickDir','out','Box','off','XColor',ink,'YColor',ink,...
        'GridColor',[.83 .87 .91],'GridAlpha',1,'NextPlot','add',...
        'TickLength',[.016 .016],'LineWidth',.55);
    xlim(ax,[0 max(a.t)]); xticks(ax,0:.5:max(a.t)); ylim(ax,lim); yticks(ax,ticks);
    if k>1, yticklabels(ax,{}); end
    grid(ax,'on');
    plot(ax,a.t,a.m(:,1),'--','Color',orange,'LineWidth',1.08);
    plot(ax,a.t,a.m(:,2),'-.','Color',blue,'LineWidth',1.08);
    plot(ax,a.t,a.y,'-','Color',ink,'LineWidth',1.0);
    text(ax,.03,.95,sprintf('(%c)',96+k),'Units','normalized',...
        'VerticalAlignment','top','FontSize',9,'FontWeight','bold','Color',ink);
end
drawnow;
print(f,fullfile(out,"GB_Fig20_"+g+".pdf"),'-dpdf','-painters');
end

function key(ax,x,y,name,colour,style)
line(ax,x+[0 23],[y y],'Color',colour,'LineStyle',style,'LineWidth',1.2);
text(ax,x+28,y,name);
end
