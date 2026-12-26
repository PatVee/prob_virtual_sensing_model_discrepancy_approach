function gb_fig18(R,out)
% GB_FIG18  Measured and predicted strains, peak deflections and bogie loads.
% Branch 1 includes the modal correction. Branch 2 is a separate refit.
assert(numel(R)==2);
for m=1:2
    P=R(m);
    assert(isequal(string(P.ids(:)),["2025_run04";"2025_run12";"2025_run22"]));
    assert(isequal(string(P.names(:)),["A058";"A070";"B031";"B081";"BA";"BB"]));
    assert(isequal(size(P.mu),[8 3 2]) && numel(P.weighed)==8);
    assert(all(isfinite([P.mu(:);P.weighed(:);P.qlo(:);P.qhi(:)])) && all(P.qlo<=P.qhi,'all'));
    for j=1:6
        for i=1:3
            v=P.X{j,i};assert(size(v,2)==6 && all(isfinite(v),'all') && all(v(:,5)<=v(:,6)));
            R(m).X{j,i}=sortrows(v,1);
        end
    end
end
for field={'weighed','speed','exitTime'}
    a=R(1).(field{1});b=R(2).(field{1});assert(max(abs(a(:)-b(:)))<1e-7);
end
for j=1:6
    for i=1:3
        % Never pair predictions on different grids or against different observations.
        assert(max(abs(R(1).X{j,i}(:,1:2)-R(2).X{j,i}(:,1:2)),[],'all')<1e-7);
    end
end
drawruns(R,3,out);
end

function drawruns(R,m,out)
cmp=m==3;P=R(min(m,2));names=string(P.names);
tags={'Two','Three','Comparison'};
titles={'2-bearing translation   |   79 FE modes','3-bearing translation   |   79 FE modes',...
    '2- and 3-bearing translation   |   79 FE modes with modal correction'};
W=446;H=553;ink=[.03 .05 .075];blue=[.00 .35 .615];orange=[.81 .30 .025];
pale=[.785 .894 .96];gridc=[.835 .865 .9];
f=figure('Visible','off','Color','w','Units','points','Position',[20 20 W H],...
   'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H],...
   'PaperPositionMode','manual','Renderer','painters','DefaultAxesFontName','Arial',...
   'DefaultTextFontName','Arial','DefaultAxesFontSize',8.1,'DefaultTextFontSize',8.6,...
   'DefaultAxesLabelFontSizeMultiplier',1.07);
cl=onCleanup(@()close(f)); %#ok<NASGU>
b=axes('Parent',f,'Units','normalized','Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],...
   'Visible','off','NextPlot','add','DefaultTextHorizontalAlignment','left',...
   'DefaultTextColor',ink,'DefaultTextInterpreter','none');
text(b,7,543,'Garather Bach','FontWeight','bold','FontSize',10.5);
text(b,439,543,titles{m},'HorizontalAlignment','right','FontSize',9.3);
if cmp
    key(b,7,527,'Measured',ink,'-',.83);
    key(b,91,527,'3 bearings',blue,'-',1.07);
    key(b,178,527,'2 bearings',orange,'--',1.03);
    patch(b,[266 283 283 266],[523 523 531 531],pale,'EdgeColor','none');
    text(b,288,527,'95% prediction interval (3 bearings)');
else
    key(b,7,527,'Measured',ink,'-',.83);
    key(b,78,527,'With correction',blue,'-',1.07);
    key(b,168,527,'Refit without modal correction',orange,'--',1.03);
    patch(b,[315 331 331 315],[523 523 531 531],pale,'EdgeColor','none');
    text(b,335,527,'95% interval (corrected)');
end
xx=[39 177 315];w=125;yy=[455 396 337 278 201 148 26];hh=[51 51 51 51 45 45 72];
for i=1:3
    rid=char(extractAfter(string(P.ids(i)),'run'));
    text(b,xx(i)+w/2,508,sprintf('Run %s  (%.1f km/h)',rid,P.speed(i)),...
        'HorizontalAlignment','center','FontSize',9.2,'FontWeight','bold','VerticalAlignment','bottom');
end
for j=1:6
    z=vertcat(R(1).X{j,:},R(2).X{j,:});
    mn=min(0,min(z(:,2:6),[],'all'));mx=max(0,max(z(:,2:6),[],'all'));
    if j<=4
        step=20;if mx-mn>97,step=30;end
        lim=[mn-3 mx+3];unit='\mu\epsilon';
    else
        step=3;lim=[mn-.32 mx+.32];unit='mm';
    end
    tks=step*ceil(lim(1)/step):step:lim(2);
    if numel(tks)>5,tks=tks(1:2:end);end
    for i=1:3
        ax=makeaxes(f,xx(i),yy(j),w,hh(j),gridc,ink);
        v=P.X{j,i};t=v(:,1);ylim(ax,lim);yticks(ax,tks);
        if i==1,ylabel(ax,[char(names(j)) ' (' unit ')']);else,yticklabels(ax,{});end
        if j<=4
            xlim(ax,[t(1) t(end)]);xticks(ax,0:floor(t(end)));
            if j~=4,xticklabels(ax,{});end
        else
            xlim(ax,[min(0,t(1)) max(18.4,t(end))]);xticks(ax,0:4:16);
            if j~=6,xticklabels(ax,{});end
        end
        % In the comparison P is R(2). Columns 5 and 6 are the
        % pointwise 95% prediction limits of the corrected fit.
        patch(ax,[t;flipud(t)],[v(:,5);flipud(v(:,6))],pale,'EdgeColor','none',...
            'Tag',sprintf('response95_%d_%d',j,i));
        if cmp
            alt=R(1).X{j,i}(:,3);
        else
            alt=v(:,4);
        end
        if j<=4
            for l=[0 P.exitTime(i)],plot(ax,[l l],lim,':','Color',[.32 .38 .42],'LineWidth',.82);end
        end
        plot(ax,t,v(:,3),'-','Color',blue,'LineWidth',1.04);
        plot(ax,t,alt,'--','Color',orange,'LineWidth',.91);
        plot(ax,t,v(:,2),'-','Color',ink,'LineWidth',.66);
    end
end
text(b,239,258,'Time from bridge entry (s)','HorizontalAlignment','center','FontSize',9);
text(b,239,128,'Longitudinal position (m)','HorizontalAlignment','center','FontSize',9);
y=111;line(b,[12 25],[y y],'Color',ink,'LineWidth',1.6);text(b,30,y,'Static weighing');
line(b,[111 111],y+[-6 6],'Color',blue,'LineWidth',.85);
line(b,111,y,'Marker','o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',4);
if cmp
    text(b,118,y,'3 bearings, mean and 95% interval');
    line(b,[281 281],y+[-6 6],'Color',orange,'LineWidth',.85);
    text(b,288,y,'2 bearings, mean and 95% interval');
else
    text(b,118,y,'Corrected mean and 95% interval');
    text(b,288,y,'Mean without correction');
end
line(b,281,y,'Marker','d','Color',orange,'MarkerFaceColor','w','LineWidth',.95,'MarkerSize',4.4);
allLoads=[P.weighed(:);R(1).mu(:);R(2).mu(:);reshape([R(1).qlo(:,:,1) R(2).qlo(:,:,1) ...
    R(1).qhi(:,:,1) R(2).qhi(:,:,1)],[],1)];
loadlim=[min(180,min(allLoads))-13 max(360,max(allLoads))+13];
for i=1:3
    ax=makeaxes(f,xx(i),yy(7),w,hh(7),gridc,ink);
    xlim(ax,[.46 8.54]);xticks(ax,1:8);ylim(ax,loadlim);yticks(ax,180:60:360);
    ax.XGrid='off';
    if i==1,ylabel(ax,'Bogie load (kN)');else,yticklabels(ax,{});end
    for k=1:8
        plot(ax,k+[-.36 .36],P.weighed(k)*[1 1],'-','Color',ink,'LineWidth',1.44);
    end
    intervals(ax,P,i,-.165,'o',blue,blue);
    if cmp
        intervals(ax,R(1),i,.165,'d',orange,'w');
    else
        plot(ax,(1:8)'+.165,P.mu(:,i,2),'d','Color',orange,'MarkerFaceColor','w',...
            'MarkerSize',3.6,'LineStyle','none','LineWidth',.95);
    end
end
text(b,239,6,'Bogie number','HorizontalAlignment','center','FontSize',9);
drawnow;stem=['GB_Fig18_' tags{m}];
print(f,fullfile(out,[stem '.pdf']),'-dpdf','-painters');
end

function intervals(ax,P,i,offset,marker,c,face)
x=(1:8)'+offset;avg=P.mu(:,i,1);
errorbar(ax,x,avg,avg-P.qlo(:,i,1),P.qhi(:,i,1)-avg,marker,'Color',c,...
    'LineStyle','none','LineWidth',.82,'MarkerFaceColor',face,'MarkerSize',3.55,'CapSize',4.4);
end

function a=makeaxes(f,x,y,w,h,g,ink)
a=axes('Parent',f,'Units','points','Position',[x y w h],'Color','none',...
    'TickDir','out','TickLength',[.016 .016],'Box','off','Layer','bottom',...
    'LineWidth',.57,'XColor',ink,'YColor',ink,'GridColor',g,'GridAlpha',1);
hold(a,'on');grid(a,'on');
end

function key(b,x,y,s,c,ls,lw)
line(b,[x x+17],[y y],'Color',c,'LineStyle',ls,'LineWidth',lw);
text(b,x+22,y,s);
end
