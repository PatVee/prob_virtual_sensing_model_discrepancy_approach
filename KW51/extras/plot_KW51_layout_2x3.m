function files=plot_KW51_layout_2x3(studyRoot,out)
% Figure 4. Same held-out simulations for each reference layout.
history=fullfile(studyRoot,'layout_responses');
S=readtable(fullfile(studyRoot,'section_errors.csv'),'TextType','string');
L=readtable(fullfile(studyRoot,'layout_results.csv'),'TextType','string');
names=["current_3","selected_3","selected_6"];
% Recover each station's largest RMSE over both tracks and all adjacent faces.
profiles=cell(1,2);
for j=1:2
    girders=["A" "C"];
    u=S(S.girder==girders(j),:);
    [xx,~,ii]=unique(round(u.chainage,4));
    yy=zeros(numel(xx),3);
    for a=1:3
        k=u.layout==names(a);
        assert(numel(unique(ii(k)))==numel(xx));
        yy(:,a)=accumarray(ii(k),u.rmse(k),[],@max);
    end
    profiles{j}=[xx yy];
end
assert(size(profiles{1},1)+size(profiles{2},1)==144);
for a=1:3
    assert(abs(max([profiles{1}(:,a+1);profiles{2}(:,a+1)])-L.test_J(L.layout==names(a)))<1e-5);
end
series=cell(1,6);series(1:2)=profiles;
for j=1:2
    ids=[0 7]; kinds={'end_C','Leuven_C_minus_A'};
    for k=1:2
        f=fullfile(history,sprintf('case_%d_%s.csv',ids(j),kinds{k}));
        D=readtable(f,'VariableNamingRule','preserve');
        y=D{:,{'t','truth','current_3_mean','selected_3_mean','selected_6_mean'}};
        assert(all(isfinite(y),'all') && all(diff(y(:,1))>0));
        series{2*j+k}=y;
    end
end
% Physical width matches the 6.65 inch original. All text is at least as large.
W=478.8; H=323;
fig=figure('Visible','off','Color','white','Name','KW51 gauge layouts', ...
    'NumberTitle','off','Units','points','Position',[50 50 W H], ...
    'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H],...
    'PaperPositionMode','manual','InvertHardcopy','off');
guard=onCleanup(@()close(fig));
ink=[.10 .13 .17]; palette=[.38 .38 .38;163/255 68/255 23/255;0 90/255 117/255;128/255 55/255 119/255];
style={'-','--','-','-.'}; lw=[2.5 1.25 1.35 1.1];
font='Arial';tickPt=9.75;labelPt=10;titlePt=10.75;keyPt=10;
me=[char(956) char(949)]; sep=[' ' char(183) ' '];
ta=['Track A' sep '12 axles' sep '29 m/s'];tb=['Track B' sep '24 axles' sep '34 m/s'];
captions={'Girder A','Girder C',ta,ta,tb,tb};
units={['Strain RMSE (' me ')'],['Strain RMSE (' me ')'],['Strain (' me ')'],'Displacement (mm)',...
    ['Strain (' me ')'],'Displacement (mm)'};
lims={[0 8.3],[0 8.3],[-46 12],[-.12 2.1],[-52 12],[-.96 .35]};
yt={0:2:8,0:2:8,-45:15:0,0:.6:1.8,-40:20:0,-.8:.4:0};
% Column-major lettering retains (a,b), (c,d) and (e,f) as companion panels.
left=[34 194 357]; low=[188 38]; aw=112; ah=91;
axesList=gobjects(1,6);legendHandles=gobjects(1,4);
for p=1:6
    data=series{p}; col=ceil(p/2);row=1+mod(p-1,2);
    ax=axes('Parent',fig,'Units','points','Position',[left(col) low(row) aw ah], ...
        'PositionConstraint','innerposition','Box','off','Color','white',...
        'FontName',font,'FontUnits','points','FontSize',tickPt,'LineWidth',.65,...
        'XColor',ink,'YColor',ink,'TickDir','out','TickLength',[.022 .02], ...
        'GridColor',[.845 .861 .877],'GridAlpha',1,'Layer','bottom','Tag',sprintf('Panel_%c',96+p));
    axesList(p)=ax;hold(ax,'on');grid(ax,'on');
    ax.XMinorGrid='off';ax.YMinorGrid='off';
    if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar),ax.Toolbar.Visible='off';end
    if p<=2
        first=2; step=8;xt=0:20:100;xl='Distance from Leuven (m)';
    else
        first=1;step=max(1,floor(size(data,1)/8));xt=0:2:6;xl='Time from entry (s)';
    end
    % Preserve the published scale when it fits. If the simulated range
    % changes, include every curve without clipping the extremes.
    assert(all(isfinite(data),'all'));
    lo=min(data(:,2:end),[],'all');hi=max(data(:,2:end),[],'all');
    if lo<lims{p}(1) || hi>lims{p}(2)
        stepY=median(diff(yt{p}));
        ext=stepY*[floor(lo/stepY),ceil(hi/stepY)];
        yt{p}=ext(1):stepY:ext(2);
        lims{p}=ext+[-.08 .08]*stepY;
    end
    for a=first:4
        y=data(:,a-first+2);
        h=plot(ax,data(:,1),y,'Color',palette(a,:),'LineStyle',style{a}, ...
            'LineWidth',lw(a),'Tag',sprintf('Series%d',a));
        if a==4
            set(h,'Marker','o','MarkerIndices',1:step:numel(y),'MarkerSize',3.3,...
                'MarkerFaceColor','white','MarkerEdgeColor',palette(a,:));
        end
        if p==3,legendHandles(a)=h;end
    end
    xlim(ax,[data(1,1) data(end,1)]);xticks(ax,xt);xtickangle(ax,0);ylim(ax,lims{p});yticks(ax,yt{p});
    if p==4||p==6,ytickformat(ax,'%.1f');end
    xlabel(ax,xl,'FontSize',labelPt,'FontName',font,'Color',ink,'Interpreter','none');
    ylabel(ax,units{p},'FontSize',labelPt,'FontName',font,'Color',ink,'Interpreter','none');
    title(ax,sprintf('(%c) %s',96+p,captions{p}),'FontWeight','normal',...
        'FontName',font,'Color',ink,'FontSize',titlePt,'Interpreter','none');
end
% Centre the longer track headings over the plot plus its y-axis labels.
drawnow
for p=3:6
    t=axesList(p).Title;t.Units='points';pt=t.Position;
    pt(1)=aw/2-13;t.Position=pt;
end
key=legend(axesList(3),legendHandles,{'Simulated truth','Installed 3','Selected 3','Selected 6'},...
    'Orientation','horizontal','NumColumns',4,'Box','off','FontName',font,'FontSize',keyPt,...
    'TextColor',ink,'AutoUpdate','off','Interpreter','none');
key.Units='points';key.ItemTokenSize=[23 13];
drawnow
kpos=key.Position;
key.Position=[(W-kpos(3))/2 H-kpos(4)-3 kpos(3:4)];
drawnow
% Verify the complete plotted time series and each per-station profile.
for p=1:6
    a=axesList(p);xy=series{p};first=1+(p<=2);
    for j=first:4
        h=findobj(a,'Tag',sprintf('Series%d',j));
        assert(isscalar(h)&&isequal(h.XData(:),xy(:,1))&&isequal(h.YData(:),xy(:,j-first+2)));
    end
    assert(a.FontSize>=9 && a.XLabel.FontSize>=9.5 && a.YLabel.FontSize>=9.5 && a.Title.FontSize>=10.5);
    inset=a.TightInset;pos=a.Position;
    titleBox=a.Title;titleBox.Units='points';bounds=titleBox.Extent;
    % Text extents differ across graphics backends.
    fprintf('Panel %c  x %.1f..%.1f y %.1f..%.1f\n',96+p,pos(1)-inset(1),pos(1)+pos(3)+inset(3),pos(2)-inset(2),pos(2)+pos(4)+inset(4));
end
assert(key.FontSize>=9.5);
fprintf('Legend [points] %s\n',mat2str(key.Position,4));
stem=fullfile(out,'Fig04_layout_comparison');
files=struct('pdf',[stem '.pdf'],'fig',[stem '.fig'],'preview',[stem '.png']);
print(fig,files.pdf,'-dpdf','-vector');
print(fig,files.preview,'-dpng','-r240');
savefig(fig,files.fig);
fprintf('Verified 22 complete series. Maximum RMSE decrease at fixed gauge count: %.3f percent.\n',...
    100*(1-L.test_J(L.layout=="selected_3")/L.test_J(L.layout=="current_3")));
end
