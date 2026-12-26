function plot_D1_native(root,out)
% Figure 3. Rail peaks at the original sample rate.
if ~isfolder(fullfile(out,'editable')), mkdir(fullfile(out,'editable')); end
cache=fullfile(root,'results','D1_rail.mat');
if isfile(cache)
    load(cache,'t','y','det');
else
    [t,y,det]=nativeRail(root);
    save(cache,'t','y','det');
end
m = det.markerIndices;
assert(numel(m)==12 && all(diff(m)>0));
% Validate the marked raw extrema independently of the detection envelope.
[~,extrema] = kwc_identify_axles(t(m),struct('auto_axle_max_missing',0));
assert(extrema.axle_count==12 && isempty(extrema.unmatched_candidate_indices));
det.markerCheck = extrema;
fprintf('Raw extrema geometry RMS %.4f m. No interpolation.\n',extrema.geometry_rmse_m);
W=525; H=194;
f=figure('Visible','off','Color','white','Units','points','Position',[30 30 W H], ...
    'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H], ...
    'Name','D1 | Recorded rail strain','NumberTitle','off','InvertHardcopy','off', ...
    'UserData',det,'MenuBar','none','ToolBar','none');
finish = onCleanup(@()close(f));
ax=axes(f,'Units','points','Position',[57 43 W-70 H-75], ...
    'XGrid','on','YGrid','on','GridAlpha',.15,'GridColor',[0 0 0], ...
    'FontName','Arial','FontSize',12,'TickDir','out','Box','off', ...
    'NextPlot','add','LineWidth',.65,'XColor',[.14 .14 .14],'YColor',[.14 .14 .14]);
% Retain every stored sample in the displayed time window.
xlim(ax,[14.94 18.05]); ylim(ax,[-128 55]);
xticks(ax,15:.5:18); xtickformat(ax,'%.1f'); yticks(ax,-100:50:50);
k = t>=14.94 & t<=18.05;
assert(all(k(m)) && min(y(k))>-110 && max(y(k))<55);
navy = [0 76 129]/255; rust=[183 63 9]/255;
line(ax,xlim(ax),[0 0],'Color',[.65 .68 .70],'LineWidth',.55,'HandleVisibility','off');
a = plot(ax,t(k),y(k),'Color',navy,'LineWidth',1.05,'Tag','Stored strain');
b = plot(ax,t(m),y(m),'o','MarkerSize',6.3,'MarkerFaceColor',rust, ...
    'MarkerEdgeColor','w','LineWidth',.75,'Tag','Detected peaks');
for i=1:numel(m)
    text(ax,t(m(i)),-116,num2str(i),'HorizontalAlignment','center', ...
        'FontName','Arial','FontSize',10.7,'FontWeight','bold','Color',[.16 .19 .23]);
end
assert(all(ismember(b.XData,a.XData)) && isequal(b.YData(:),y(m)));
xlabel(ax,'Time in record (s)','FontSize',12);
ylabel(ax,'Rail strain (\mu\epsilon)','FontSize',12);
head = axes(f,'Position',[0 0 1 1],'Visible','off','XLim',[0 W],'YLim',[0 H]);
text(head,7,H-13,'D1  |  Track A  |  1 Dec 2019, 17:11:18', ...
    'FontName','Arial','FontSize',12,'FontWeight','bold');
lg = legend(ax,[a b],{'Stored strain (sgRAAB)','Detected peaks'}, ...
    'Orientation','horizontal','Interpreter','none','Box','off','FontSize',11.5);
lg.ItemTokenSize = [19 10]; drawnow;
lg.Units = 'points'; p=lg.Position;
lg.Position = [W-6-p(3) H-13-p(4)/2 p(3:4)];
assert(lg.Position(1)>231,'Legend overlaps passage heading.');
fprintf('D1 header / legend split at %.1f pt.\n',lg.Position(1));
dest=fullfile(out,'Fig03_rail_peaks');
print(f,[dest '.pdf'],'-dpdf','-vector');
savefig(f,fullfile(out,'editable','Fig03_rail_peaks.fig'),'compact');
end

function [t,strain,det] = nativeRail(root)
% Re-evaluate the rail peak detector on the stored samples. No interpolation.
D = load(fullfile(root,'results','prepared.mat'),'P','dev','archives');
event = D.P{D.dev(1)};
assert(strcmp(event.id,'traindata_20191201_171118') && strcmp(event.track,'A'));
temp = tempname;
mkdir(temp);
cleanup = onCleanup(@()rmdir(temp,'s'));
entry = kw51bearingio.catalog(fullfile(root,'data'),temp,{event.id});
raw = load(entry.path,'predat_sg');
sg = raw.predat_sg;
fs = double(sg.fs);
names = {'sgRAAB','sgRABB'};
[ok,idx] = ismember(names,cellstr(sg.labels));
assert(all(ok));
X = double(sg.tdata(:,idx))*1e6;
t = (0:size(X,1)-1)'/fs;
assert(all(isfinite(X),'all'));
% Remove the pre-passage median for detection only, preserve plotted samples.
filtered = kw51_filter(X-median(X(1:floor(fs),:),1),40,fs);
sc = median(abs(filtered-median(filtered,1)),1);
energy = sum((filtered./max(sc,1e-9)).^2,1);
[~,j] = max(energy);
assert(j==1 && max(energy)/min(energy)>=1.5);
strain = X(:,j);
% Preserve the smoothing interval and minimum separation in seconds.
width = 2*round((.015*fs-1)/2)+1;
minSep = ceil(.060*fs);
env = conv(abs(filtered(:,j)),ones(width,1)/width,'same');
med = median(env);
threshold = max(med+4*1.4826*median(abs(env-med)),.08*max(env));
p = kw51_peaks(env,threshold,minSep);
[matched,geom] = kwc_identify_axles(t(p),struct('auto_axle_max_missing',0));
assert(numel(matched)==12 && isempty(geom.inferred_axle_indices));
% Locate the local absolute strain extremum on the stored trace near each
% detected centre. Both the detector index and marker index are retained.
m = zeros(size(p));
a = round(.010*fs);
level = median(strain(1:floor(fs)));
for k=1:numel(p)
    window = max(1,p(k)-a):min(numel(t),p(k)+a);
    [~,b] = max(abs(strain(window)-level));
    m(k) = window(b);
end
det = struct('event',event.id,'gauge',names{j},'fs',fs,'detectorIndices',p, ...
    'markerIndices',m,'detectedTime',t(p),'markerTime',t(m), ...
    'markerStrain',strain(m),'matchedTime',matched,'check',geom, ...
    'smoothSamples',width,'minimumSpacingSamples',minSep);
fprintf('D1  %s  %.7f Hz  %d peaks / %d matched, spatial RMS %.4f m\n', ...
    names{j},fs,numel(p),numel(matched),geom.geometry_rmse_m);
fprintf('First and last markers %.4f, %.4f s. Native sample extrema %.2f and %.2f microstrain.\n', ...
    t(m(1)),t(m(end)),min(strain),max(strain));
end
