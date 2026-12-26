function obs=kw51_score_observations(file,E)
% Called after fitting. Load only the original strain and displacement groups.
raw=load(file,'predat_sg','predat_d');t=E.time_s(:);obs=cell(1,4);
labels={'sgBD1718C','sgBD2324C','dABLA','dABLC'};
for j=1:4
    if j<=2, group='predat_sg'; else, group='predat_d'; end
    if ~isfield(raw,group),continue;end
    channel=raw.(group); col=find(strcmp(cellstr(channel.labels),labels{j}));
    if numel(col)~=1,continue;end
    measured=double(channel.tdata(:,col));
    native=kw51_native_clock(channel,E.strain_start_sdn);
    base=native>=0 & native<1;
    if any(~isfinite(measured)) || ~any(base),continue;end
    if j<=2, cutoff=10; scale=1e6; else, cutoff=min(.8,.4*double(channel.fs)); scale=1e3; end
    measured=kw51_filter(measured,cutoff,double(channel.fs))*scale;
    measured=measured-median(measured(base));
    if j<=2
        ts=t; truth=interp1(native,measured,t,'linear',NaN);
    else
        sel=native>=t(1) & native<=t(end); ts=native(sel); truth=measured(sel);
    end
    obs{j}=struct('time',ts,'truth',truth,'cutoff',cutoff);
end
end
