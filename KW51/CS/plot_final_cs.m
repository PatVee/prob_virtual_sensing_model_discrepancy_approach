function plot_final_cs(folder)
% One plot for the bogie estimates and one for the held-out histories.
if nargin<1 || isempty(folder),folder=fileparts(mfilename('fullpath'));end
A=load(fullfile(folder,'KW51_final_comparison.mat'));q=A.report.loads;
col=[.37 .38 .40;.53 .32 .62;.8 .31 .04;.05 .47 .59;.67 .09 .16;.02 .21 .41];
markers={'s','x','o','^','d','v'};sty={'none',':','--','--','-','-'};
names={'Empty Desiro','CS without bearing variability','CS two','CS four','Proposed two','Proposed four'};
f=figure('Color','w','Visible','off','Position',[80 80 1360 810]);guard=onCleanup(@()close(f));
T=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
for j=1:4
    a=nexttile(T);hold(a,'on');grid(a,'on');
    idx=A.loads.Passage==j;n=nnz(idx);
    for i=1:6
        h(i)=plot(a,1:n,q(idx,i),'Color',col(i,:),'LineStyle',sty{i},'Marker',markers{i},...
            'MarkerSize',7,'LineWidth',1.65); %#ok<AGROW>
    end
    yline(a,120,'-','Color',[.72 .72 .72],'HandleVisibility','off');
    set(a,'FontSize',12,'FontName','Arial','Box','off','TickDir','out','GridAlpha',.16,'XTick',1:n,'YTick',[120 160 200 240 280 320 360]);
    xlim(a,[.5 n+.5]);ylim(a,[93 max(380,10*ceil(max(q(idx,:),[],'all')/10)+10)]);xlabel(a,'Bogie in crossing order');ylabel(a,'Load (kN)');
    track='A';if j==1,track='B';end
    title(a,sprintf('E%d   |   Track %s',j,track),'FontSize',13);
    if j==1
        lg=legend(a,h,names,'FontSize',12,'Orientation','horizontal','Box','off');lg.Layout.Tile='north';
    end
end
save_plot(f,fullfile(folder,'KW51_Final_CS_Loads'));clear guard
for b=1:2
    f=figure('Color','w','Visible','off','Position',[60 60 1610 1000]);guard=onCleanup(@()close(f));
    T=tiledlayout(f,4,4,'TileSpacing','compact','Padding','compact');
    for j=1:4
        for k=1:4
            a=nexttile(T);hold(a,'on');grid(a,'on');z=A.curves{j,k};
            h1=plot(a,z(:,1),z(:,2),'Color',[.22 .24 .27],'LineWidth',1.8);
            h2=plot(a,z(:,1),z(:,3+b),'--','Color',col(2+b,:),'LineWidth',1.5);
            h3=plot(a,z(:,1),z(:,5+b),'-','Color',col(4+b,:),'LineWidth',1.3);
            set(a,'FontSize',12,'FontName','Arial','TickDir','out','Box','off','GridAlpha',.16);xlim(a,z([1 end],1)');
            if k<=2,ylabel(a,'Strain (\mu\epsilon)');else,ylabel(a,'Movement (mm)');end
            if j==4,xlabel(a,'Time from entry (s)');end
            if j==1,title(a,A.report.sensors(k),'Interpreter','none','FontSize',13);end
            if k==1,ylabel(a,{sprintf('E%d',j),'Strain (\mu\epsilon)'});end
            if k==1 && j==1
                lg=legend(a,[h1 h2 h3],{'Measured',sprintf('CS with %d bearings',b*2),sprintf('Proposed with %d bearings',b*2)},...
                    'FontSize',12,'Orientation','horizontal','Box','off');lg.Layout.Tile='north';
            end
        end
    end
    save_plot(f,fullfile(folder,sprintf('KW51_Final_CS_Histories_%dB',2*b)));clear guard
end
end
function save_plot(f,stem)
exportgraphics(f,[stem '.pdf'],'ContentType','vector','BackgroundColor','white');savefig(f,[stem '.fig'],'compact');
end
