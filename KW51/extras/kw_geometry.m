function kw_geometry(root,figDir,Nodes,Elements,element,face,labels)
%KW_GEOMETRY Figure 1. Oblique view of the FE beams and deck plan.
% Called after the section-force maps identify the five instrumented faces.
% kw_geometry(root,figDir) redraws the plot from the cached coordinates.
run = fullfile(root,'results');
cache = fullfile(run,'geometry.mat');
if nargin==2
    data = load(cache,'G');
    G = data.G;
else
    % Use the FE section nodes, not the midpoint of each beam element.
    [ok,e] = ismember(element(:),Elements(:,1));
    assert(all(ok) && numel(e)==5 && all(ismember(face,[1 2])));
    station = Elements(sub2ind(size(Elements),e,4+face(:)));
    [ok,n] = ismember([station;3;4],Nodes(:,1));
    assert(all(ok) && numel(labels)==7);
    G.xyz = Nodes(n,2:4);
    G.channels = string(labels(:));
    G.key = ["R1";"R2";"R3";"T1";"T2";"D1";"D2"];
    assert(isequal(G.channels,["sgBD1011A";"sgBD1415A";"sgBD2728A"; ...
        "sgBD1718C";"sgBD2324C";"dABLA";"dABLC"]));
    [ok,b] = ismember((1:4)',Nodes(:,1));
    assert(all(ok));
    G.support = Nodes(b,2:4);
    % Keep the assembled beam network. Omit shell edges and reference nodes.
    beam = Elements(Elements(:,2)~=3,:);
    [ok,b] = ismember(beam(:,5:6),Nodes(:,1));
    assert(all(ok,'all'));
    G.edge0 = Nodes(b(:,1),2:4);
    G.edge1 = Nodes(b(:,2),2:4);
    G.section = beam(:,3);
    G.length = max(Nodes(floor(Nodes(:,1)/1000)==101,2));
    G.width = diff(G.support(1:2,2));
    assert(G.length>115 && G.width>11 && all(diff(G.xyz(1:3,1))>0));
    % Track centrelines follow the three blueprint stations used by
    % xrail_2_P in the October 2025 KU Leuven FE model.
    G.railX = linspace(0,G.length,241)';
    knots = [0 58.158 115.658];
    G.railY = [polyval(polyfit(knots,[7.24 8.81 7.24],2),G.railX), ...
               polyval(polyfit(knots,[3.24 4.80 3.24],2),G.railX)];
    save(cache,'G');
    stations = table(G.key,G.channels,[station;3;4],G.xyz(:,1),G.xyz(:,2), ...
        G.xyz(:,3),'VariableNames',{'key','channel','node','x_m','y_m','z_m'});
    writetable(stations,fullfile(run,'geometry_sensors.csv'));
end
if ~isfolder(fullfile(figDir,'editable')), mkdir(fullfile(figDir,'editable')); end
W=526; H=327;
f = figure('Visible','off','Color','white','Name','KW51 | FE geometry', ...
    'NumberTitle','off','Units','points','Position',[40 40 W H], ...
    'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H], ...
    'PaperPositionMode','manual','InvertHardcopy','off','Renderer','painters');
guard=onCleanup(@()close(f)); %#ok<NASGU>
ax=axes(f,'Units','points','Position',[0 0 W H],'Visible','off', ...
    'NextPlot','add','XLim',[0 W],'YLim',[0 H]);
ink=[.10 .16 .21]; gray=[.38 .44 .49];
blue=[0 76 129]/255; rust=[183 63 9]/255; gold=[150 98 0]/255;
rail=[0 109 96;106 63 144]/255;
colors=[blue;rust;gold;ink];
keys={'Reference strain','Target strain','Target displacement','Bearing'};
centres=[18 148 254 419];
for c=1:4
    mark([centres(c) 314],c);
    label(centres(c)+10,314,keys{c},ink,'left',10.6);
end
% Oblique projection. The plan below uses a common horizontal and vertical scale.
uv = @(p)[49+3.03*p(:,1)+1.78*p(:,2), ...
          201-.34*p(:,1)+1.72*p(:,2)+4.00*p(:,3)];
a=uv(G.edge0); b=uv(G.edge1);
% Draw deck members first, then diagonals, braces, arches and main girders.
segments(G.section==5 | G.section==6,[.81 .84 .86],.26);
segments(~ismember(G.section,[1 2 5 6]),[.53 .59 .63],.53);
segments(G.section==2,gray,.94);
segments(G.section==1,ink,1.05);
for c=1:2
    for side=[-1 1]
        q = uv([G.railX,G.railY(:,c)+side*1.435/2,1.756*ones(size(G.railX))]);
        plot(ax,q(:,1),q(:,2),'Color',rail(c,:),'LineWidth',.75);
    end
end
support=uv(G.support);
for c=1:4
    mark(support(c,:)-[0 4],4);
end
% Separate the labels from the mesh and keep the seven channel names intact.
pos=[127 134;225 122;342 119;281 288;382 267;427 138;435 205];
m=uv(G.xyz);
for k=1:7
    role=1+(k>3)+(k>5);
    color=colors(role,:);
    xy=pos(k,:); endpt=xy; align='center';
    if k<=5
        endpt(2)=xy(2)+sign(m(k,2)-xy(2))*8;
    else
        endpt(1)=xy(1)-4; align='left';
    end
    line(ax,[m(k,1) endpt(1)],[m(k,2) endpt(2)],'Color',color,'LineWidth',.65);
    mark(m(k,:),role);
    label(xy(1),xy(2),char(G.key(k)+"  "+G.channels(k)),color,align,10.5);
end
% Plan, with the ends and track assignment independent of the viewing angle.
scale=393/G.length; x0=65; y0=39;
x1=x0+scale*G.length; y1=y0+scale*G.width;
label(x0,98,'Brussels',ink,'left',10.7);
label((x0+x1)/2,98,'Deck plan',ink,'center',10.7);
label(x1,98,'Leuven',ink,'right',10.7);
for c=1:2
    for side=[-1 1]
        plot(ax,x0+scale*G.railX,y0+scale*(G.railY(:,c)+side*1.435/2), ...
            'Color',rail(c,:),'LineWidth',.95);
    end
    label(x0-8,y0+scale*G.railY(1,c),['Track ' char('A'+c-1)],rail(c,:),'right',10.4);
end
line(ax,[x0 x1],[y1 y1],'Color',ink,'LineWidth',1.1);
line(ax,[x0 x1],[y0 y0],'Color',ink,'LineWidth',1.1);
label(x1+7,y1,'Girder C',ink,'left',10.4);
label(x1+7,y0,'Girder A',ink,'left',10.4);
for k=1:4
    mark([x0 y0]+scale*G.support(k,1:2),4);
end
line(ax,[x0 x1],[31 31],'Color',gray,'LineWidth',.5);
ticks=[0:20:100 G.length];
for v=ticks
    u=x0+scale*v;
    line(ax,[u u],[28 31],'Color',gray,'LineWidth',.5);
    label(u,21,sprintf('%g',v),ink,'center',9);
end
label((x0+x1)/2,7,'Longitudinal coordinate x (m)',ink,'center',10.3);
print(f,fullfile(figDir,'Fig01_geometry.pdf'),'-dpdf','-vector');
savefig(f,fullfile(figDir,'editable','Fig01_geometry.fig'),'compact');

    function label(x,y,s,color,horiz,pt)
        text(ax,x,y,s,'FontName','Arial','FontSize',pt,'Interpreter','none', ...
            'HorizontalAlignment',horiz,'VerticalAlignment','middle','Color',color);
    end

    function mark(p,kind)
        shapes={'s','o','d','^'}; sizes=[6.5 6.5 7.5 6.5];
        edge=[1 1 1]; fill=colors(kind,:); lw=.7;
        if kind==2 || kind==4
            edge=fill; fill=[1 1 1]; lw=1.15;
        end
        line(ax,p(1),p(2),'LineStyle','none','Marker',shapes{kind}, ...
            'MarkerSize',sizes(kind),'MarkerEdgeColor',edge,'MarkerFaceColor',fill, ...
            'LineWidth',lw);
    end

    function segments(which,color,lw)
        nanRow=NaN(nnz(which),1);
        xx=[a(which,1),b(which,1),nanRow]';
        yy=[a(which,2),b(which,2),nanRow]';
        line(ax,xx(:),yy(:),'LineWidth',lw,'Color',color);
    end
end
