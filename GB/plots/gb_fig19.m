function gb_fig19(S,plotDir)
% GB_FIG19  Signed bearing contributions at four gauges for run 04.
% The two corrected fits use the same time vector with no rescaling.
idx = find(string({S.id}) == "2025_run04");
assert(isscalar(idx),'Expected exactly one 2025_run04 record.');
q = S(idx); t = q.t(:); y = q.curves;
gauges = string(q.gauges(:));
assert(isequal(gauges,["A058";"A070";"B031";"B081"]));
assert(isequal(size(y),[numel(t) 4 3 2]) && all(isfinite(y(:))));
assert(all(isfinite(t)) && all(diff(t)>0) && t(1)<0 && t(end)>q.exit);
assert(max(abs(y(:,:,1,1)),[],'all')<1e-8,'Unexpected b1 in the two-bearing fit.');
% Same shared vertical scale as the original signed contribution plots.
lo = min(0,min(y(:))); hi = max(0,max(y(:))); span = hi-lo;
assert(span>0);
lim = [lo-.09*span hi+.11*span];
target = diff(lim)/5;
choices = [1 1.5 2 2.5 3 4 5 6 8 10]*10^floor(log10(target));
[~,j] = min(abs(log(choices/target))); step = choices(j);
ticks = (ceil(lim(1)/step):floor(lim(2)/step))*step;
ink = [23 31 41]/255; grey = [100 112 126]/255;
col = [196 76 9;0 124 102;0 83 145]/255;
fw = 450; fh = 201; bottom = 30.2; ah = 104;
f = figure('Visible','off','Color','w','Units','points','Position',[40 30 fw fh],...
    'PaperUnits','points','PaperSize',[fw fh],'PaperPosition',[0 0 fw fh],...
    'PaperPositionMode','manual','Renderer','painters','InvertHardcopy','off',...
    'DefaultAxesFontName','Helvetica','DefaultTextFontName','Helvetica',...
    'DefaultAxesFontSize',9.6,'DefaultTextFontSize',10.1,...
    'MenuBar','none','ToolBar','none','Name','Garather Bach | Run 04 | Bearing comparison');
finish = onCleanup(@()close(f)); %#ok<NASGU>
page = axes('Parent',f,'Units','normalized','Position',[0 0 1 1],...
    'Visible','off','XLim',[0 fw],'YLim',[0 fh],'NextPlot','add',...
    'DefaultTextInterpreter','none','DefaultTextColor',ink,...
    'DefaultTextVerticalAlignment','middle','Clipping','off','Tag','LegendAndTitles');
heading = sprintf('Run 04   |   %.1f km/h   |   79 modes with modal correction',q.speed);
h = text(page,fw/2,fh-9,heading,'FontSize',10.5,'FontWeight','bold',...
    'HorizontalAlignment','center');
drawnow; ex = h.Extent;
line(page,[7 ex(1)-6],[1 1]*(fh-9),'Color',grey,'LineWidth',.5);
line(page,[ex(1)+ex(3)+6 fw-7],[1 1]*(fh-9),'Color',grey,'LineWidth',.5);
% The key uses the same locations for a given bearing in both models.
labels = {'{\it b}_1  BB (1.0 m)','{\it b}_2  BA (17.4 m)','{\it b}_3  BB (17.4 m)'};
modelName = {'Two bearings','Three bearings'};
lx = [100 213 333]; ly = fh-[25 40];
for m = 1:2
    text(page,8,ly(m),modelName{m},'FontSize',10,'FontWeight','bold');
    for j = 1:3
        if m==1 && j==1
            text(page,lx(j)+25,ly(m),'{\it b}_1  restrained','Interpreter','tex','Color',grey,'FontSize',9.9);
            continue
        end
        trace(page,lx(j)+[0 10 20],ly(m)*[1 1 1],col(j,:),m,j,2,'key');
        text(page,lx(j)+25,ly(m),labels{j},'Interpreter','tex','FontSize',9.9);
    end
end
x0 = 38; gap = 10.4; aw = (445.1-x0-3*gap)/4;
left = x0+(0:3)*(aw+gap); mid = (x0+left(4)+aw)/2;
text(page,7.8,bottom+ah/2,'Strain contribution (\mu\epsilon)','Interpreter','tex',...
    'Rotation',90,'HorizontalAlignment','center','FontSize',10.4);
text(page,mid,6.9,'Time from entry (s)','FontSize',10.2,'HorizontalAlignment','center');
for g = 1:4
    text(page,left(g)+aw/2,bottom+ah+10,sprintf('(%c)  %s',96+g,char(gauges(g))),...
        'HorizontalAlignment','center','FontSize',10.1,'FontWeight','bold');
    ax = axes('Parent',f,'Units','points','Position',[left(g) bottom aw ah],...
        'Box','off','NextPlot','add','Color','w','XColor',ink,'YColor',ink,...
        'XLim',[t(1) t(end)],'YLim',lim,'XTick',0:floor(t(end)),'YTick',ticks,...
        'LineWidth',.5,'TickDir','out','TickLength',[.018 .018],'Tag',char(gauges(g)),...
        'XGrid','on','YGrid','on','GridColor',[89 107 125]/255,...
        'GridAlpha',.25,'GridLineStyle','-','Layer','bottom','FontSize',9.6);
    if g>1, yticklabels(ax,{}); end
    line(ax,t([1 end]),[0 0],'Color',[.57 .61 .65],'LineWidth',.6);
    for xt = [0 q.exit]
        line(ax,[xt xt],lim,'Color',grey,'LineStyle',':','LineWidth',.78);
    end
    % All signed terms are plotted at the recorded times. Stagger symbols
    % along the time axis to separate nearly coincident b1 and b3 traces.
    for m = 1:2
        order = [2 3]; if m==2, order = [2 3 1]; end
        for j = order
            positions = [.27 .66 1.24 1.86 2.84; .12 .72 1.33 2.10 3.04; .45 .89 1.54 2.34 3.32];
            mt = positions(j,:);
            ix = arrayfun(@(v)find(abs(t-v)==min(abs(t-v)),1),mt);
            key = sprintf('%s_%dB_b%d',char(gauges(g)),m+1,j);
            h = trace(ax,t,y(:,g,j,m),col(j,:),m,j,ix,key);
            assert(isequal(h.XData(:),t) && isequal(h.YData(:),y(:,g,j,m)));
        end
    end
end
drawnow;
stem = 'GB_Fig19_Run04';
print(f,fullfile(plotDir,[stem '.pdf']),'-dpdf','-painters');
fprintf('Saved %s. Four gauges, five traces per gauge, %d samples per trace.\n',...
    fullfile(plotDir,[stem '.pdf']),numel(t));
end

function h = trace(ax,x,y,c,m,j,ix,key)
if m==1
    h = line(ax,x,y,'Color',c,'LineStyle','-','LineWidth',1.22,'Tag',key);
else
    markers = {'o','s','^'};
    h = line(ax,x,y,'Color',c,'LineStyle','--','LineWidth',1.05,'Tag',key,...
        'Marker',markers{j},'MarkerIndices',ix,'MarkerSize',3.3,...
        'MarkerFaceColor','white','MarkerEdgeColor',c);
end
end
