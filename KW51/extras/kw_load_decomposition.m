function kw_load_decomposition(g,figdir)
% KW_LOAD_DECOMPOSITION  Figure 6, KW51 loads and discrepancy corrections.
% The full-minus-load term includes all corrections present in that model.
% Use the original measurement clock of each target. The M0 control series
% is a separate refit and does not enter this subtraction.
figdir=char(figdir);
if ~isfolder(figdir),mkdir(figdir);end
T=readtable(fullfile(g,'curves.csv'),'TextType','string','VariableNamingRule','preserve');
assert(all(ismember({'event','model','target','time_s','measured','load','full'},...
    T.Properties.VariableNames)),'Missing decomposition data in curves.csv.');
models=["Blueprint","Two","Four"];
targets=["sgBD1718C","dABLC"];
headings={'(a)  Blueprint model','(b)  Two-bearing model','(c)  Four-bearing model'};
events={'E1  |  Track B  |  24 Dec 2019, 17:01:17','E2  |  Track A  |  11 Jan 2020, 17:13:13'};
titles={'sgBD1718C (\mu\epsilon)','dABLC (mm)'};
curves=cell(3,4);
xlimAll=[inf -inf;inf -inf];
ylimAll=[-12 36;-1.6 2.6];
for r=1:3
    for j=1:4
        e=ceil(j/2); k=mod(j-1,2)+1;
        idx=(T.event==("E"+e)) & T.model==models(r) & T.target==targets(k);
        a=sortrows(T(idx,:),'time_s');
        assert(height(a)>2 && all(diff(a.time_s)>0),'Invalid clock for E%d, %s, %s.',...
            e,models(r),targets(k));
        v=[a.time_s a.measured a.full a.load a.full-a.load];
        assert(all(isfinite(v),'all') && max(abs(v(:,4)+v(:,5)-v(:,3)))<1e-8);
        if r>1
            base=curves{1,j};
            assert(isequal(v(:,1:2),base(:,1:2)),...
                'Different observations for the same passage and target.');
        end
        curves{r,j}=v;
        xlimAll(e,:)=[min(xlimAll(e,1),v(1,1)) max(xlimAll(e,2),v(end,1))];
        pad=[.5 .04];
        ylimAll(k,:)=[min(ylimAll(k,1),min(v(:,2:5),[],'all')-pad(k)),...
            max(ylimAll(k,2),max(v(:,2:5),[],'all')+pad(k))];
    end
end
% Physical dimensions and line colours match the KW51 history figures.
w=450;h=510;
ink=[.07 .07 .07]; grey=[.45 .45 .45]; blue=[0 99 159]/255; rust=[187 70 12]/255;
col=[grey;ink;blue;rust];
style={'-','-','--','-.'}; lw=[.92 1.28 .95 .95];
labels={'Measured','Full prediction','Load contribution','Discrepancy correction'};
f=figure('Visible','off','Color','w','Units','points','Position',[24 24 w h],...
    'PaperUnits','points','PaperSize',[w h],'PaperPosition',[0 0 w h],...
    'PaperPositionMode','manual','Name','KW51 | Load and correction terms',...
    'MenuBar','none','ToolBar','none','NumberTitle','off','InvertHardcopy','off',...
    'DefaultAxesFontName','Arial','DefaultTextFontName','Arial',...
    'DefaultAxesFontSize',9.4,'DefaultTextFontSize',10,'UserData',curves);
finish=onCleanup(@()close(f)); %#ok<NASGU>
page=axes('Parent',f,'Units','normalized','Position',[0 0 1 1],...
    'XLim',[0 w],'YLim',[0 h],'Visible','off','NextPlot','add','Clipping','off',...
    'DefaultTextColor',ink,'DefaultTextHorizontalAlignment','center',...
    'DefaultTextVerticalAlignment','middle','DefaultTextInterpreter','none');
for e=1:2
    x=114+222*(e-1);
    text(page,x,500,events{e},'FontWeight','bold','FontSize',10);
    line(page,x+[-105 105],[491 491],'Color',[.68 .71 .74],'LineWidth',.57);
end
x0=[26 136 248 358]; pw=84; ph=94;
for r=1:3
    y0=350-150*(r-1);
    text(page,w/2,y0+122,headings{r},'FontWeight','bold','FontSize',10.7);
    for j=1:4
        e=ceil(j/2); k=mod(j-1,2)+1; v=curves{r,j};
        text(page,x0(j)+pw/2,y0+104,titles{k},'Interpreter','tex',...
            'FontWeight','bold','FontSize',9.8);
        ax=axes('Parent',f,'Units','points','Position',[x0(j) y0 pw ph],...
            'NextPlot','add','Box','off','TickDir','out','TickLength',[.02 .02],...
            'XColor',ink,'YColor',ink,'LineWidth',.5,'GridColor',[0 0 0],...
            'GridAlpha',.16,'YGrid','on','XGrid','on',...
            'XLim',xlimAll(e,:),'YLim',ylimAll(k,:),...
            'XTick',0:2:floor(xlimAll(e,2)),'XTickLabelRotation',0,...
            'Tag',sprintf('E%d_%s_%s',e,models(r),targets(k)));
        if k==1
            yticks(ax,-10:10:30);
        else
            yticks(ax,-1:.5:2.5);
            ytickformat(ax,'%.1f');
        end
        line(ax,xlim(ax),[0 0],'Color',[.58 .60 .62],'LineWidth',.5);
        for b=1:4
            plot(ax,v(:,1),v(:,b+1),'LineWidth',lw(b),'LineStyle',style{b},...
                'Color',col(b,:),'Tag',labels{b},'DisplayName',labels{b});
        end
    end
end
text(page,w/2,24,'Time from entry (s)','FontSize',10.2);
key=[20 95 189 299];
for b=1:4
    line(page,key(b)+[0 19],[7.5 7.5],'Color',col(b,:),'LineStyle',style{b},'LineWidth',lw(b));
    text(page,key(b)+22,7.5,labels{b},'HorizontalAlignment','left','FontSize',9.7);
end
drawnow;
dest=fullfile(figdir,'Fig06_load_decomposition');
print(f,[dest '.pdf'],'-dpdf','-vector');
savefig(f,[dest '.fig'],'compact');
fprintf('Saved %s.pdf and .fig\n',dest);
end
