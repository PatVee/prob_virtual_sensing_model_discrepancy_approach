function [two,four]=plot_kw51_signed_bearings_m0(runDir,folder)
% Project the signed movements and check their sum against the refits.
D = load(fullfile(runDir,'prepared.mat'),'tw','c2','ev','c','evalIdx','dev','ids');
T = readtable(fullfile(runDir,'curves.csv'),'TextType','string');
matched = readtable(fullfile(runDir,'matched.csv'),'TextType','string');
ids = ["traindata_20191224_170117","traindata_20200111_171313"];
targets = ["sgBD1718C","sgBD2324C"];
tracks = ["B","A"];
assert(numel(D.dev)==16 && isempty(intersect(D.dev,D.evalIdx)));
assert(isequal(string(D.c.dev(:)),D.ids(D.dev)) && isequal(string(D.c2.dev(:)),D.ids(D.dev)));
for tag=["Two","Four"]
if tag=="Two", events=D.tw; scale=D.c2.scale; else, events=D.ev; scale=D.c.scale; end
for j = 1:2
    key = "E" + j;
    e = events{D.evalIdx(j)};
    row = matched(matched.role==key,:);
    assert(height(row)==1 && row.event==ids(j) && string(e.p.id)==ids(j) && ...
        row.track==tracks(j) && row.track==string(e.p.track) && row.axles==numel(e.p.at));
    file = load(fullfile(runDir,ids(j)+"_"+tag+"_predictions.mat"),'M0');
    for k = 1:2
        panel = 2*(j-1)+k;
        curves = sortrows(T(T.event==key & T.model==tag & T.target==targets(k),:),'time_s');
        result(panel) = components(e,file.M0,scale,key,k,targets(k),curves); %#ok<AGROW>
        r = result(panel);
        fprintf('%s  %s  %s  M0  %d samples | maximum reconstruction error %.3g microstrain\n', ...
            tag,key,targets(k),numel(r.time),r.errorUE);
    end
end
if tag=="Two",two=result;else,four=result;end
end
for j=1:4
    assert(isequal(two(j).time,four(j).time) && strcmp(two(j).id,four(j).id));
end
if ~isfolder(folder), mkdir(folder); end
drawHistories(two,four,folder);
end

function out = components(e,fit,s,key,k,target,curves)
% Reproduce the strain rows of g20_fit with the saved posterior means.
t = e.p.t(:);
n = numel(t);
q = fit.bogie_kN(:)/200;
a = fit.bearing_coefficients(:);
nm=numel(a)-3; nb=nm/5;
assert(ismember(nb,[2,4]) && numel(q)*2==numel(e.p.at) && isequal(t,fit.time_s(:)));
assert(isequal(t,fit.(target).t(:)) && s>0 && isfinite(s));
H = s*reshape(e.H(:,3+k,:),n,[]);
Z = s*reshape(e.Z(:,3+k,:),n,nm+3);

% rb_design has already included axle count and passage progress in Z.
% rb_four orders the longitudinal DOFs as 101, 201, 301 and 401.
names = {'Brussels A','Brussels C','Leuven A','Leuven C'};
names=names(end-nb+1:end);
motions = zeros(n,nb);
for b = 1:nb
    idx = 5*(b-1)+(1:5);
    motions(:,b) = Z(:,idx)*a(idx);
end
% Adding common translation at the four bearings must leave strain unchanged.
if nb==4
    assert(max(abs(sum(reshape(Z(:,1:20),n,5,4),3)),[],'all')<1e-8);
end
fromLoad = H*q;
fromRestraint = Z(:,nm+(1:3))*a(nm+(1:3));
raw = [motions fromLoad fromRestraint];
assert(max(abs(sum(raw,2)-fit.raw_target_mean(:,k)))<1e-8, ...
    'The signed terms fail to reproduce the raw M0 prediction.');

% Project on the full record before restricting to the Figure 8/9 window.
% Verify additivity after filtering and median baseline removal as well.
ref = fit.(target).mean(:);
parts = rb_project(raw,t,t,10);
bearing = rb_project(Z(:,1:nm)*a(1:nm),t,t,10);
assert(max(abs(parts(:,nb+1)-fit.load_term{k}(:)))<1e-8);
assert(max(abs(sum(parts(:,1:nb),2)-bearing))<1e-8);
assert(max(abs(sum(parts,2)-ref))<1e-8);
[ok,idx] = ismembertol(curves.time_s,t-e.p.kin(2),1e-7,'DataScale',1);
assert(height(curves)>0 && all(ok) && all(diff(idx)==1),'Review time grid differs.');
parts = parts(idx,:);
err = max(abs(sum(parts,2)-curves.control));
assert(all(isfinite(parts),'all') && err<1e-7 && ...
    max(abs(ref(idx)-curves.control))<1e-7,'Mismatch with the saved M0 curve.');
out = struct('event',char(key),'track',char(e.p.track),'id',e.p.id,'target',char(target), ...
    'time',curves.time_s,'timeOrigin','first axle entry, seconds','units','microstrain', ...
    'bearingOrder',{names},'bearingUE',parts(:,1:nb),'combinedBearingUE',bearing(idx), ...
    'loadUE',parts(:,nb+1),'restraintUE',parts(:,nb+2),'refitUE',curves.control, ...
    'errorUE',err,'fit','M0','scale',s);
end

function drawHistories(two,four,folder)
% Figure 9. Use common limits and bearing styles for the two M0 refits.
w=450; h=277;
data=[reshape(two,1,4);reshape(four,1,4)];
names=four(1).bearingOrder;
assert(isequal(two(1).bearingOrder,names(3:4)));
col=[136 60 125;193 76 9;0 124 102;0 83 145]/255;
markers={'o','none','s','none'};
styles={'-','-','-','--'};
ink=[23 31 41]/255;
rows={'Two bearings','Four bearings'};
limits=[-7 11];
for r=1:2
    for j=1:4
        d=data(r,j);
        assert(numel(d.time)>2 && all(diff(d.time)>0) && size(d.bearingUE,2)==2*r);
        assert(isequal(d.bearingOrder,names(5-2*r:4)));
        assert(strcmp(d.target,data(1,j).target) && strcmp(d.event,data(1,j).event));
        assert(all(isfinite(d.bearingUE),'all'));
        limits=[min(limits(1),floor(min(d.bearingUE,[],'all')-.3)),...
                max(limits(2),ceil(max(d.bearingUE,[],'all')+.3))];
    end
end
f=figure('Visible','off','Color','w','Units','points','Position',[28 28 w h],...
    'PaperUnits','points','PaperSize',[w h],'PaperPosition',[0 0 w h],...
    'PaperPositionMode','manual','Name','KW51 | Signed bearing contributions',...
    'MenuBar','none','ToolBar','none','NumberTitle','off','InvertHardcopy','off',...
    'DefaultAxesFontName','Arial','DefaultTextFontName','Arial','UserData',data);
finish=onCleanup(@()close(f)); %#ok<NASGU>
% Reserve a separate strip for the location key and the event headings.
layout=tiledlayout(f,2,4,'TileSpacing','compact','Padding','tight');
layout.Units='normalized';layout.OuterPosition=[0 0 1 (h-31)/h];
ticks=2*ceil(limits(1)/2):2:limits(2);
panels=gobjects(2,4);
for r=1:2
    for j=1:4
        k=4*(r-1)+j;
        d=data(r,j);t=d.time(:);y=d.bearingUE;
        ax=nexttile(layout,k);panels(r,j)=ax;
        set(ax,'NextPlot','add','Box','off','FontSize',9.4,...
            'TickDir','out','TickLength',[.02 .02],'XColor',ink,'YColor',ink,...
            'XLim',[t(1) t(end)],'XTick',0:2:floor(t(end)),'XTickLabelRotation',0,...
            'YLim',limits,'YTick',ticks,'YGrid','on','XGrid','on',...
            'GridColor',[.36 .42 .49],'GridAlpha',.27,'LineWidth',.5,...
            'Tag',sprintf('%s_%s_%dB',d.event,d.target,2*r));
        if j>1
            yticklabels(ax,{});
        else
            ylabel(ax,rows{r},'FontSize',10,'FontWeight','bold','Color',ink);
        end
        if r==1
            xticklabels(ax,{});
            title(ax,d.target,'FontWeight','bold','FontSize',9.8,'Color',ink);
        end
        line(ax,xlim(ax),[0 0],'Color',[.55 .57 .60],'LineWidth',.55);
        nb=size(y,2);
        for b=[2:2:nb 1:2:nb]
            idx=b+4-nb;
            ix=round((.055+.08*(idx==3):.16:.97)*(numel(t)-1))+1;
            plot(ax,t,y(:,b),'Color',col(idx,:),'LineStyle',styles{idx},...
                'LineWidth',1.14,'Marker',markers{idx},'MarkerSize',3.2,...
                'MarkerIndices',ix,'MarkerFaceColor','white',...
                'DisplayName',names{idx},'Tag',names{idx});
        end
        text(ax,.035,.94,sprintf('(%c)',96+k),'Units','normalized','FontSize',9.5,...
            'FontWeight','bold','VerticalAlignment','top','Color',ink,...
            'BackgroundColor','w','Margin',.35);
    end
end
xlabel(layout,'Time from entry (s)','FontName','Arial','FontSize',10,'Color',ink);
ylabel(layout,'Strain contribution (\mu\epsilon)','FontName','Arial','FontSize',10,'Color',ink);
drawnow;
% Locate each heading over the paired panels even when the installed font
% changes the amount of space reserved for the vertical tick labels.
f.Units='pixels';box=f.Position;f.Units='points';centre=zeros(1,2);
for j=1:2
    a=getpixelposition(panels(1,2*j-1),true);
    b=getpixelposition(panels(1,2*j),true);
    centre(j)=w*(a(1)+b(1)+b(3))/(2*box(3));
end
header=axes('Parent',f,'Units','normalized','Position',[0 (h-31)/h 1 31/h],...
    'Visible','off','XLim',[0 w],'YLim',[0 31],'NextPlot','add','Clipping','off',...
    'DefaultTextFontSize',10,'DefaultTextColor',ink,'DefaultTextInterpreter','none');
left=[75 153 231 302];
for b=1:4
    x=left(b);
    line(header,x+[0 10 20],[23 23 23],'Color',col(b,:),'LineWidth',1.14,...
        'LineStyle',styles{b},'Marker',markers{b},'MarkerIndices',2,...
        'MarkerSize',3.2,'MarkerFaceColor','w');
    text(header,x+23,23,names{b},'FontSize',9.8);
end
for j=1:2
    d=data(1,2*j-1);
    for side=[-1 1]
        line(header,centre(j)+side*[38 91],[8 8],'Color',[.65 .68 .70],'LineWidth',.55);
    end
    text(header,centre(j),8,[d.event '   |   Track ' d.track],...
        'HorizontalAlignment','center','FontWeight','bold','FontSize',10);
end
drawnow;
dest=fullfile(char(folder),'Fig09_signed_bearings_M0');
print(f,[dest '.pdf'],'-dpdf','-vector');
savefig(f,[dest '.fig'],'compact');
fprintf('Saved %s.pdf and .fig\n',dest);
end
