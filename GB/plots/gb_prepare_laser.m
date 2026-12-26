function L=gb_prepare_laser(cfg)
% GB_PREPARE_LASER  Read PLSW and GNSS recordings after the two case fits.
% Recompute both kinds of laser validation from raw time series. The
% initial station check follows the original BA-first campaign screening.
% A record with unusable BA is excluded. BB can be missing on its own.
arch=load(fullfile(cfg.results,'Archive.mat'),'A');
A=arch.A;
prep=jsondecode(fileread(fullfile(cfg.root,'config','preprocessing_config.json')));
m=load(fullfile(cfg.results,'Two','M079.mat'),'F');
x=sort(m.F.x(:)); events=string(m.F.ev(:));
sen=readtable(bw_zip_get(A,'sensors_bridge_LT_W24.csv'),'TextType','string');
files=string({A.members.name});
q=struct([]); checks=table;
for i=1:numel(events)
    id=events(i); tag=extractAfter(id,"_run"); number=str2double(tag);
    if ~any(startsWith(files,"PLSW_ICETD_"+tag+"_DT_2025_",'IgnoreCase',true))
        continue
    end
    las=bw_zip_event(A,2025,number,true);
    lm=string(h5read(las,'/metadata').');
    qa=pre_screen(las,lm,"BA",x);
    if nnz(qa)<3, continue, end
    qb=pre_screen(las,lm,"BB",x);
    br=bw_zip_event(A,2025,number,false);
    [~,filename]=fileparts(char(br));
    datePart=regexp(filename,'DT_(\d{4}_\d{2}_\d{2})','tokens','once');
    assert(~isempty(datePart),'Missing date in %s.',filename);
    day=string(datePart{1});
    % Use the same rail clock supplied to both fits. No predicted
    % amplitudes enter the timing correction.
    p=bw4_input(cfg.results,id);
    [gate,dur]=bw4_gate(p.entry_s,p.speed_m_s,prep);
    [offset,lag,pairs,r]=gb_sensor_clock(br,las,sen,p.entry_s,dur);
    checks=[checks;table(id,day,offset,lag,pairs,r,nnz(qa),nnz(qb),...
        'VariableNames',{'Event','Day','Epoch_s','Lag_s','Pairs','Correlation',...
        'Initial_BA','Initial_BB'})]; %#ok<AGROW>
    n=height(checks);
    q(n).path=las; q(n).t=p.time_s(:); q(n).gate=gate; q(n).entry=p.entry_s;
end
assert(height(checks)==20 && numel(unique(checks.Day))==3,...
    'GB:LaserCohort','The 2025 laser data must contain 20 usable passages on three days.');
L=struct([]); checks.Applied_s=zeros(height(checks),1);
girders=["BA","BB"];
for i=1:height(checks)
    id=checks.Event(i);
    % One shift per validation day. No test-day laser or model prediction
    % informs this shift. The offset uses GNSS for this particular passage.
    shift=median(checks.Lag_s(checks.Day~=checks.Day(i)));
    checks.Applied_s(i)=shift;
    for j=1:2
        g=girders(j);
        if g=="BB" && checks.Initial_BB(i)<3, continue, end
        a=laser_history(q(i),g,x,checks.Epoch_s(i),shift);
        a.event=id; a.target=g;
        if isempty(L), L=a; else, L(end+1)=a; end %#ok<AGROW>
    end
end
assert(nnz(string({L.target})=="BA")==20 && nnz(string({L.target})=="BB")==19,...
    'GB:LaserCohort','Expected 20 BA records and 19 BB records.');
save(fullfile(cfg.results,'Laser.mat'),'L','checks','-v7');
writetable(checks,fullfile(cfg.results,'GB23_LaserClock.csv'));
end

function good=pre_screen(file,lm,g,x)
part=lm(:,lm(2,:)=="disp_data_"+g);
if isempty(part), good=false(0,1); return, end
xx=str2double(part(8,:));
y=double(h5read(file,"/disp_data_"+g).');
good=part(7,:)=="ok" & xx>=x(1) & xx<=x(end) & sum(isfinite(y),1)>=20;
end

function a=laser_history(run,g,x,offset,shift)
% Match the native station completeness check on the whole model window.
% Only interpolate isolated gaps for filtering. Use the original finite
% measurement timestamps to interpolate back to the common crossing grid.
file=run.path; t=run.gate; u=run.t;
md=string(h5read(file,'/metadata').'); md=md(:,md(2,:)=="disp_data_"+g);
xx=str2double(md(8,:));
Y=double(h5read(file,"/disp_data_"+g).');
T=double(h5read(file,"/time_data_"+g).');
assert(isequal(size(T),size(Y)) && size(Y,2)==numel(xx));
fs=1/median(diff(mean(T,2,'omitnan')),'omitnan');
[b,a0]=butter(4,min(10,.4*fs)/(fs/2),'low');
good=find(md(7,:)=="ok" & xx>=x(1) & xx<=x(end));
obs=nan(numel(t),numel(good)); clock=obs; keep=false(1,numel(good));
for j=1:numel(good)
    k=good(j);
    assert(md(4,k)=="mm" && md(5,k)=="s");
    ts=T(:,k)-offset-run.entry; y=Y(:,k);
    ii=find(isfinite(ts)&isfinite(y));
    if numel(ii)<20, continue, end
    assert(all(diff(ts(ii))>0));
    fullTime=ts(ii); dt=median(diff(fullTime));
    tt=fullTime(fullTime>=u(1) & fullTime<=u(end));
    if numel(tt)<3 || tt(1)-u(1)>1.5*dt || u(end)-tt(end)>1.5*dt || any(diff(tt)>1.5*dt)
        continue
    end
    keep(j)=true;
    yy=interp1(ii,y(ii),min(max((1:numel(y))',ii(1)),ii(end)),'linear');
    nb=max(5,min(numel(yy),floor(fs))); yy=filtfilt(b,a0,yy-mean(yy(1:nb)));
    obs(:,j)=interp1(fullTime+shift,yy(ii),t,'linear',NaN);
    clock(:,j)=interp1(fullTime,yy(ii),t,'linear',NaN);
end
assert(any(keep),'No complete laser station for %s / %s.',file,g);
[positions,order]=sort(xx(good(keep)));
cols=find(keep); cols=cols(order);
a.x=positions(:); a.t=t; a.aligned=obs(:,cols); a.clock=clock(:,cols);
[~,mid]=min(abs(a.x-mean(x))); rows=find(all(isfinite(a.aligned),2));
assert(numel(rows)>2 && all(diff(a.x)>0));
[~,peak]=max(abs(a.aligned(rows,mid)));
a.meas=a.aligned(rows(peak),:)';
end
