function figPath = plot_KW51_temporal_sensitivity_AR(inputDir,outDir)
% Figure 13. Check the plotted metrics against all four passage tables.
if ~isfolder(outDir), mkdir(outDir); end
readScores=@(f) readtable(fullfile(inputDir,f),'TextType','string','VariableNamingRule','preserve');
settings=["dt10","primary","dt40","dt20_rho5","dt20_rho8"];
labels=["sgBD1718C","sgBD2324C","dABLC"];
stride=[5 10 20 10 10]; rho=[0 0 0 .5 .8];
S=table;
for j=1:4
    t=readScores("E"+j+"_scores.csv");
    assert(all(t.event=="E"+j) && numel(unique(t.id))==1,'Incorrect passage label.');
    S=[S;t]; %#ok<AGROW>
end
assert(numel(unique(S.id))==4,'Repeated evaluation passage.');
Q=readScores('comparison.csv');
v=zeros(numel(settings),3,3);
for i=1:numel(settings)
    for j=1:3
        s=S(S.setting==settings(i)&S.target==labels(j),:);
        assert(height(s)==4 && numel(unique(s.event))==4);
        assert(all(s.stride==stride(i)) && all(s.rho10==rho(i)));
        % Each passage has equal weight. Width is averaged over its scoring
        % times and divided by the measured range before taking the median.
        y=[100*median(s.relative_width),mean(s.coverage_pct),100*median(s.NRMSE)];
        a=Q(Q.setting==settings(i)&Q.target==labels(j),:);
        assert(height(a)==1 && max(abs(y-[100*a.width4 a.coverage4 100*a.error4]))<1e-7,...
            'Mismatch with the E1-E4 sensitivity summary.');
        v(i,j,:)=y;
    end
end
W=520;H=259;
f=figure('Visible','off','Units','points','Position',[30 30 W H], ...
    'Color','w','PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H], ...
    'InvertHardcopy','off','MenuBar','none','ToolBar','none','NumberTitle','off',...
    'Name','KW51 | Sampling interval and temporal correlation');
guard=onCleanup(@()close(f));
f.UserData=struct('values',v,'settings',settings,'channels',labels,'times_s',stride/50,...
    'correlation',rho,'metrics',["median relative width (%)","mean coverage (%)","median NRMSE (%)"]);
frame=axes(f,'Units','normalized','Position',[0 0 1 1],'Visible','off','XLim',[0 W],...
    'YLim',[0 H],'NextPlot','add','DefaultTextFontName','Arial','DefaultTextFontSize',10.5,...
    'DefaultTextInterpreter','none','DefaultTextHorizontalAlignment','center');
colors=[0 96 156;186 68 13;0 117 93]/255;
symbols={'o','s','d'}; styles={'-','--','-'};
names={'sgBD1718C','sgBD2324C','Leuven C','Nominal 95%'};
kx=[35 152 271 377];
for k=1:4
    if k<=3
        line(frame,kx(k)+[0 21],[H-11 H-11],'Color',colors(k,:),'LineWidth',1.4,'LineStyle',styles{k});
        plot(frame,kx(k)+10.5,H-11,symbols{k},'MarkerSize',5.3,'MarkerEdgeColor',colors(k,:),...
            'MarkerFaceColor','white','LineWidth',1.3);
    else
        line(frame,kx(k)+[0 21],[H-11 H-11],'Color',[.23 .23 .23],'LineWidth',1.25,'LineStyle',':');
    end
    text(frame,kx(k)+25,H-11,names{k},'HorizontalAlignment','left');
end
left=[42 211 380];cw=133;bottom=[134 56];ph=66;
titles={'A   Median width (%)','B   Mean coverage (%)','C   Median NRMSE (%)'};
side={'Strain','Displacement'};
lim={[22 28.6],[89.2 101.0],[3 13.5];[68 76],[74 97],[17 35]};
ticks={22:2:28,90:2:100,4:2:12;68:2:76,75:5:95,20:5:35};
for row=1:2
    text(frame,8,bottom(row)+ph/2,side{row},'Rotation',90,'FontWeight','bold','FontSize',10.2);
    for col=1:3
        if row==1
            text(frame,left(col)+cw/2,H-33,titles{col},'FontWeight','bold','FontSize',11);
        end
        ax=axes(f,'Units','points','Position',[left(col) bottom(row) cw ph], ...
            'XLim',[.5 5.5],'YLim',lim{row,col},'XTick',1:5,'YTick',ticks{row,col}, ...
            'TickLength',[.016 .016],'NextPlot','add','FontName','Arial','FontSize',10, ...
            'XColor',[.12 .12 .12],'YColor',[.12 .12 .12],'Box','off','Layer','bottom',...
            'TickDir','out','LineWidth',.6,'XGrid','on','YGrid','on','GridAlpha',.15,...
            'GridColor',[0 0 0],'XTickLabelRotation',0);
        ax.Tag=sprintf('Row%dMetric%d',row,col);
        if row==1
            ax.XTickLabel={}; ids=1:2;
        else
            ax.XTickLabel={'0.10','0.20','0.40','0.5','0.8'}; ids=3;
            text(frame,left(col)+cw*.30,28,'Interval (s)','FontSize',10.3);
            text(frame,left(col)+cw*.80,28,'AR(1)  \rho','Interpreter','tex','FontSize',10.3);
        end
        line(ax,[3.5 3.5],ax.YLim,'Color',[.44 .48 .52],'LineWidth',.8);
        if col==2
            yline(ax,95,':','Color',[.23 .23 .23],'LineWidth',1.25);
        end
        for k=ids
            yy=v(:,k,col);assert(all(yy>ax.YLim(1) & yy<ax.YLim(2)));
            % Offset paired markers slightly within each category for legibility.
            dx=0; if row==1,dx=(k-1.5)*.215;end
            plot(ax,(1:3)+dx,yy(1:3),'Color',colors(k,:),'LineWidth',1.4,'LineStyle',styles{k},...
                'Marker',symbols{k},'MarkerFaceColor','white','MarkerSize',5.3);
            plot(ax,(4:5)+dx,yy(4:5),symbols{k},'LineStyle','none','Color',colors(k,:),'MarkerFaceColor',colors(k,:),...
                'MarkerSize',5.4,'LineWidth',1);
        end
    end
end
text(frame,W/2,9,'Open symbols indicate independent noise. Filled symbols show AR(1) noise at 0.20 s.','FontSize',10.5);
drawnow;
stem='Fig13_sampling';
figPath=fullfile(outDir,[stem '.pdf']);
if ~isfolder(fullfile(outDir,'editable')), mkdir(fullfile(outDir,'editable')); end
print(f,figPath,'-dpdf','-vector');
savefig(f,fullfile(outDir,'editable',[stem '.fig']),'compact');
fprintf('Validated 45 summary values from 60 passage/target/setting records.\n');
disp(figPath);
end
