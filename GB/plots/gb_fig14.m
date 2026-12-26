function gb_fig14(cfg)
% The numerical mesh and the validation results are read-only. Grey mesh
% uses the adopted model. Teal shows the exterior details schematically.
% Lorenzen (2023) Figs 7.1c, 7.2 and 7.12, DOI 10.26083/tuprints-00026426.
% Fig 7.2a labels 1.00 m + 16.40 m + 1.00 m. Fig 7.2c does not dimension
% the walkway. Use LT-W21 in the Rupp et al. Bridge West data instead.
% Refs: metadata/ltw21_detailed.tiff and metadata/ltw21_overview.tiff
% (doi:10.5281/zenodo.19046962), confirmed in metadata.zip.
% No exact walkway width, step length or stiffener dimensions are asserted.

outputDir=cfg.figures;
c=jsondecode(fileread(fullfile(cfg.root,'config','model.json')));
fe=bw_lorenzen_mesh(c);
G=readGaugeStations(cfg.root,c.length_m);
c = fe.c;
L = c.length_m;
xb = c.bearing_x_m(:).';
yg = c.girder_y_m(:).';
h = c.girder_depth_m;
if max(abs([L xb yg h c.walkway_width_m c.handrail_height_m c.deck_z_m] - ...
           [18.4 1 17.4 0 3.3 1.3 .8 1.1 .3])) > 1e-6
    error('BW:FigureGeometry','Adjust the camera and annotation positions for this different geometry.');
end
xyz = double(fe.nodes);
faces = double(fe.shells(:,1:4));
group = double(fe.shells(:,6));
edges = double(fe.beams(:,1:2));
kind = double(fe.beams(:,7));
assert(all([faces(:);edges(:)] >= 1 & [faces(:);edges(:)] <= size(xyz,1)), ...
    'The element connectivity does not match the node list.');
xp = reshape(xyz(faces(:),1),size(faces));
yp = reshape(xyz(faces(:),2),size(faces));
patchEnd = group == 3 & (max(xp,[],2) <= c.top_patch_length_m + 1e-7 | ...
                   min(xp,[],2) >= L-c.top_patch_length_m - 1e-7);
if isfield(fe,'foundation') && ~isempty(fe.foundation)
    springNode = any(reshape(fe.foundation,6,[]) ~= 0,1).';
    patchEnd = group == 3 & all(reshape(springNode(faces(:)),size(faces)),2);
end
assert(any(patchEnd),'This drawing expects upper-flange end springs.');
if ~isfolder(outputDir), mkdir(outputDir); end
W=500; H=428;
f=figure('Name','Garather Bach | FE mesh, bearings and strain gauges','NumberTitle','off','Visible','off','Color','w', ...
    'Units','points','Position',[40 40 W H],'PaperUnits','points', ...
    'PaperSize',[W H],'PaperPosition',[0 0 W H],'InvertHardcopy','off');
finish=onCleanup(@()close(f));
f.UserData=G;
ax=axes('Parent',f,'Units','normalized','Position',[0 0 1 1], ...
    'XLim',[0 W],'YLim',[0 H],'YDir','reverse','Visible','off', ...
    'SortMethod','childorder','NextPlot','add');
% A separate projection for the illustration. No edits to fe or c.
t=.485; a=.424; ct=cos(t); st=sin(t); ca=cos(a); sa=sin(a);
R=[ct -st 0; -st*sa -ct*sa -ca];
project=@(q) [58 165]+25.2*double(q)*R.';
xy=project(xyz);
dark=[19 82 81]/255; accent=[44 115 111]/255;
tint=[193 221 215]/255; light=[231 242 239]/255;
zd=c.deck_z_m; hw=c.flange_width_m/2;
% Scale the LT-W21 section against the labelled girder axes in the plan.
% The 2117 x 2326 pixel image ltw21_detailed.tiff uses a different
% magnification from the overview. Only use distances on the section.
% Zero-based columns read across the webs and post at rows 1350-1390:
% BB web, BA web, outboard face of BA stiffener, guardrail post axis.
% The undimensioned grating is drawn from the stiffener to the post.
secCol=[933.5 1434 1460.5 1616.5];
mPerPx=diff(yg)/(secCol(2)-secCol(1));
plateOffset=(secCol(3)-secCol(2))*mPerPx;
railOffset=(secCol(4)-secCol(2))*mPerPx;
surfaceWidth=railOffset-plateOffset;
yi=yg(1)-plateOffset;yo=yg(1)-railOffset;level=zd+c.handrail_height_m;
% Verify the rendered ratio, including foreshortening in the projection.
qSection=project([xb(1) yg(2) zd;xb(1) yg(1) zd;xb(1) yi zd;xb(1) yo zd]);
rSurface=norm(qSection(4,:)-qSection(3,:))/norm(qSection(2,:)-qSection(1,:));
assert(abs(rSurface-(secCol(4)-secCol(3))/(secCol(2)-secCol(1)))<1e-10);
assert(abs(surfaceWidth-1.03)<.01 && abs(railOffset-1.20)<.01);
assert(abs(fe.c.walkway_width_m-.80)<1e-8 && isequal(fe.nodes,xyz));
fprintf('LT-W21 schematic: surface %.4f m, post offset %.4f m, width/spacing %.4f, analytical input unchanged %.3f m.\n',surfaceWidth,railOffset,rSurface,fe.c.walkway_width_m);
% Step estimate from the approx. 70 to 101 ratio in Fig 7.2(a).
cut=.70; assert(max(abs([xb(1) L-xb(2)]-1))<1e-8);
assert(railOffset>c.walkway_width_m && level>h);
tf=linspace(xb(1),xb(2),17);posts=tf(1:2:end);
% Keep the mesh above the deck and draw only the stepped end contour.
surfPoints=xyz;
bot=group==2 | (group==1 & max(reshape(xyz(faces(:),3),size(faces)),[],2)<zd+1e-7);
hide=bot & (max(xp,[],2)<=cut+1e-8 | min(xp,[],2)>=L-cut-1e-8);
% Use private vertices for the cut edges of the display polygons.
xf=xp;xf(bot,:)=min(L-cut,max(cut,xf(bot,:)));
zf=reshape(surfPoints(faces(:),3),size(faces));
displayNodes=project([xf(:) yp(:) zf(:)]);
displayFaces=reshape(1:numel(faces),size(faces));
ym=mean(yp,2);far=ym>mean(yg);
girder=yg(1)+(yg(2)-yg(1))*far;
layer=6*double(~far)+2;
flange=group==2;
layer(flange)=layer(flange)+1-2*(ym(flange)>girder(flange));
layer(group==3)=layer(group==3)+2;
layer(group==4)=5;
faceGray=[194 148 247 243]; edgeGray=[105 68 66 156];
% Schematic bearing seats.
for gy=yg
 for xx=xb
    cross=project([xx gy 0]);u=cross(1);v=cross(2);
    filledShape([u-4 v+1;u+4 v+1;u+4 v+6;u-4 v+6],73,27,.55);
    stroke([u-7 v+7;u+7 v+7],31,1.15)
 end
end
for k=1:10
    for spr=[false true]
        sel=layer==k & patchEnd==spr & ~hide;
        if ~any(sel), continue; end
        gi=group(find(sel,1));
        if spr, fc=54; ec=29; else, fc=faceGray(gi); ec=edgeGray(gi); end
        patch(ax,'Vertices',displayNodes,'Faces',displayFaces(sel,:), ...
            'FaceColor',grayRGB(fc),'EdgeColor',grayRGB(ec),'LineWidth',.30);
    end
    if k==5
        % Crossbeam lines from the retained model.
        eb=edges(kind==1,:);
        xx=reshape(xy(eb(:),1),size(eb)); yy=reshape(xy(eb(:),2),size(eb));
        line(ax,xx.',yy.','Color',grayRGB(111),'LineWidth',.57);
    end
    if k==9
        % Thin exterior web plates as in Fig. 7.1(c).
        for xs=fliplr(tf)
            detailFace([xs 0 .02;xs yi .02;xs yi h-.015;xs 0 h-.015],tint,accent,.42);
        end
    end
    if k==4 || k==10
        gy=yg(1+(k==4));
        for er=[0 1]
            endX=L*er; sx=endX+(1-2*er)*cut;
            detailEdge([endX gy zd;sx gy zd;sx gy 0],dark,.70);
        end
    end
end
% Brackets and outer stringer run between the two bearing lines.
p0=xb(1);p1=xb(2);
for xs=fliplr(posts)
    detailFace([xs yi zd;xs yo zd;xs yo zd-.12;xs yi zd-.25],tint,dark,.38);
end
detailFace([p0 yi zd;p1 yi zd;p1 yo zd;p0 yo zd],light,accent,.56);
for ys=linspace(yi,yo,6)
    detailEdge([p0 ys zd;p1 ys zd],tint,.36);
end
for xs=tf
    detailEdge([xs yi zd;xs yo zd],accent,.38);
end
detailFace([p0 yo zd;p1 yo zd;p1 yo zd-.19;p0 yo zd-.19],tint,dark,.54);
% The guardrail has intermediate and upper rails as seen in Fig 7.12.
for xs=posts
    detailEdge([xs yo zd-.06;xs yo level],dark,.93);
end
for rz=[(zd+level)/2 level]
    detailEdge([p0 yo rz;p1 yo rz],[1 1 1],1.65);
    detailEdge([p0 yo rz;p1 yo rz],dark,1.02);
end
caption([10 16],'(a)  FE mesh','left',13.3,'bold',22);
caption([10 52],'Upper-flange springs','left',12.0,'normal',22)
pointer(project([.50 yg(2) h]),[22 83;22 58]);
caption([161 51],'BB','right',12.8,'bold',22);
pointer(project([7 yg(2) h]),[172 47;165 47]);
caption([144 183],'BA','left',12.8,'bold',22);
pointer(project([3.80 0 h]),[151 157;151 170]);
caption([305 144],'Web stiffeners','center',12.1,'normal',22)
pointer(project([tf(12) yi .96]),[320 120;320 130]);
caption([285 175],'Walkway and handrail','center',12.2,'normal',22)
pointer(project([8.2 yo level]),[263 146;263 161]);
O=[439 168]; labels=[473 164;416 154;439 133]; axesNames='xyz';
for j=1:3
    arrow(O,O+31*R(:,j).',.85,40,false,4.3,1.7);
    caption(labels(j,:),['\it ' axesNames(j)],'center');
end
stroke([10 194;490 194],188,.52);
% Locate the actual flange-centre gauge stations in the orthographic view.
for n=1:height(G)
    p=project([G.xFE(n) yg(G.girder(n)) h]);
    symbol(p,G.reference(n),7.8,['Mesh_' char(G.name(n))]);
end
caption([10 213],'(b)  Bearings and strain gauges in plan','left',13.3,'bold',22);
symbol([300 208],true,9,'Ref_key');
caption([310 213],'Reference','left',12.6,'normal',22);
symbol([401 208],false,9,'Target_key');
caption([411 213],'Target','left',12.6,'normal',22);
left=76; right=409; mid=(left+right)/2; top=292; bottom=362;
s=(right-left)/diff(xb); x0=left-s*xb(1); xL=right+s*(L-xb(2));
for x=[left right]
    stroke([x 226;x 375],120,.5,'--');
end
arrow([left 232],[right 232],.5,70,true,4,1.5);
filledShape([mid-25 222;mid+25 222;mid+25 239;mid-25 239],255);
caption([mid 236],sprintf('%.1f m',diff(xb)),'center');
filledShape([x0 top;xL top;xL bottom;x0 bottom],247,117,.6);
for x=[left right]
    stroke([x top;x bottom],120,.5,'--');
end
levels=[bottom top]; stations=[left right]; gname={'BA','BB'};
for g=1:2
    y=levels(g);
    stroke([x0 y;xL y],70,1.5);
    caption([25 y+4],gname{g},'center',12.8,'bold',22);
    for j=1:2
        x=stations(j);
        stroke([x-18 y;x+18 y],255,6);
        if g==1 && j==1
            stroke([x-5 y-6;x-5 y+6],30,1.5);
            point([x y],3.4,8,.75);
            caption([x+16 y-9],'u_x = 0','center',12.6,'normal',15);
        else
            arrow([x-17 y],[x+17 y],1.03,10,true,5.1,2.45);
            point([x y],3,8,.75);
            caption([x+(3-2*j)*23 y-9+25*(g==2)], ...
                ['\it b\rm_{' num2str(2*(j-1)+g-1) '}'],'center',12.6,'normal',25);
        end
    end
end
for y=levels
    stroke([xL+5 y;451 y],94,.5);
end
arrow([445 top],[445 bottom],.5,70,true,4,1.5);
caption([450 (top+bottom)/2+3.5],sprintf('%.1f m',diff(yg)),'left');
for j=1:2
    caption([stations(j) 391],sprintf('x = %.1f m',xb(j)),'center');
end
caption([mid 324],'Vertical translation restrained at all four bearings','center',12.5,'normal',22);
caption([mid 340],'Transverse translation restrained at BA','center',12.5,'normal',22);
% Plan-view markers are on the girder centreline. Leaders keep labels apart
% without changing gauge coordinates. Print positions in the FE convention.
for n=1:height(G)
    gx=x0+s*G.xFE(n); gy=levels(G.girder(n));
    lx=gx;
    if G.name(n)=="A070",lx=gx-9;end
    if G.name(n)=="A058",lx=gx+9;end
    if G.girder(n)==1
        yn=389; yx=404; endY=375;
    else
        yn=257; yx=272; endY=277;
    end
    stroke([gx gy;lx endY],95,.65);
    caption([lx yn],char(G.name(n)),'center',12.6,'bold',22);
    caption([lx yx],sprintf('%.2f m',G.xFE(n)),'center',12,'normal',50);
    symbol([gx gy],G.reference(n),9.2,['Plan_' char(G.name(n))]);
end
drawnow;
dest='GB_Fig14_Gauges';
print(f,fullfile(outputDir,[dest '.pdf']),'-dpdf','-vector');
fprintf('Saved %s\n',fullfile(outputDir,[dest '.pdf']));

    function detailFace(q,cl,ed,w)
        pp=project(q);
        patch(ax,pp(:,1),pp(:,2),cl,'EdgeColor',ed,'LineWidth',w);
    end
    function detailEdge(q,cl,w)
        pp=project(q);
        line(ax,pp(:,1),pp(:,2),'Color',cl,'LineWidth',w);
    end
    function symbol(pos,isRef,sz,tag)
        if isRef
            mk='o'; col=[0 85 146]/255;
        else
            mk='d'; col=[190 66 8]/255;
        end
        line(ax,pos(1),pos(2),'LineStyle','none','Marker',mk,'MarkerSize',sz, ...
            'MarkerFaceColor',col,'MarkerEdgeColor','w','LineWidth',1.05,'Tag',tag);
    end

    function stroke(q,shade,width,style)
        if nargin<4, style='-'; end
        line(ax,q(:,1),q(:,2),'Color',grayRGB(shade),'LineWidth',width,'LineStyle',style);
    end
    function filledShape(q,shade,outline,width)
        if nargin<3
            patch(ax,q(:,1),q(:,2),grayRGB(shade),'EdgeColor','none');
        else
            patch(ax,q(:,1),q(:,2),grayRGB(shade),'EdgeColor',grayRGB(outline),'LineWidth',width);
        end
    end
    function point(pos,radius,shade,width)
        th=linspace(0,2*pi,32).';
        filledShape(pos+radius*[cos(th) sin(th)],shade,255,width);
    end
    function pointer(pos,q)
        stroke([pos;q],255,1.8); stroke([pos;q],22,.6); point(pos,1.65,26,.65);
    end
    function arrow(p0,p1,width,shade,both,ht,wd)
        t0=(p1-p0)/norm(p1-p0); d0=wd*[-t0(2) t0(1)];
        stroke([p0;p1],shade,width);
        filledShape([p1;p1-ht*t0+d0;p1-ht*t0-d0],shade);
        if both, filledShape([p0;p0+ht*t0+d0;p0+ht*t0-d0],shade); end
    end
    function caption(pos,str,align,sz,weight,shade)
        if nargin<4, sz=12.7; weight='normal'; shade=22; end
        text(ax,pos(1),pos(2),str,'HorizontalAlignment',align, ...
            'VerticalAlignment','baseline','FontUnits','points','FontSize',sz, ...
            'FontName','Arial','FontWeight',weight,'Color',grayRGB(shade),'Interpreter','tex');
    end
end

function value=grayRGB(shade)
value=[1 1 1]*shade/255;
end

function G=readGaugeStations(source,L)
cfg=jsondecode(fileread(fullfile(source,'config','prediction_config.json')));
names=string(cfg.model_channel_order(:));
labels=[names(cfg.reference_model_indices(:));names(cfg.target_model_indices(:))];
channels=[string(cfg.measured_reference_channels(:));string(cfg.measured_target_channels(:))];
isRef=[true(2,1);false(4,1)];
assert(isequal(labels,["A031";"B053";"A058";"A070";"B031";"B081"]));
assert(isequal(labels(3:end),string(cfg.target_labels(:))));
% Same longitudinal station coordinates as bw_lorenzen_observation_maps.
% Raw W21 and W24 metadata are checked during the analysis.
x=[5.62;9.72;10.74;12.80;5.62;14.85];
girder=1+double(startsWith(labels,"B"));
assert(all((girder==1)==contains(channels,"_BA_")));
G=table(labels,isRef,girder,x(:,1),L-x(:,1),'VariableNames', ...
    {'name','reference','girder','xRecorded','xFE'});
end


