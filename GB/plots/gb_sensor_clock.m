function [offset,lag,pairs,signedR]=gb_sensor_clock(br,las,sen,entry,dur)
% GB_SENSOR_CLOCK  Estimate registration using measured sensors only.
% A positive lag is added to the laser timestamps. GNSS one-second steps
% tie bridge sample times to the absolute laser clock. The extra shift is
% the lag with the strongest absolute median correlation over nearby pairs.
[u,~,~,~,fs]=bw_readstd_selected(br,{'GNSS_Sat_Time'});
ii=find(isfinite(u)); u=u(ii); t=(ii-1)/fs;
tick=find(diff(u)==1)+1;
assert(~isempty(tick),'No GNSS transitions in %s.',br);
offset=median(u(tick)-(t(tick)+t(tick-1))/2);
md=string(h5read(br,'/metadata').');
lm=string(h5read(las,'/metadata').');
lags=(-1.25:.005:1.25)';
curves=zeros(numel(lags),0);
for g=["BA","BB"]
    ch=sen.channel_name(startsWith(sen.channel_name,"acc_z_"+g+"_"));
    [~,which]=ismember(ch,md(1,:)); valid=which>0; idx=find(valid);
    valid(idx)=md(4,which(idx))=="ok";
    ch=ch(valid);
    if isempty(ch), continue, end
    [acc,~,rates,~,fs]=bw_readstd_selected(br,ch);
    metaL=lm(:,lm(2,:)=="disp_data_"+g);
    xxLaser=str2double(metaL(8,:)); good=metaL(7,:)=="ok";
    if ~any(good), continue, end
    yy=double(h5read(las,"/disp_data_"+g).');
    tt=double(h5read(las,"/time_data_"+g).')-offset-entry;
    for k=1:numel(ch)
        xx=sen.span_m(sen.channel_name==ch(k));
        distance=abs(xxLaser-xx); distance(~good)=inf;
        [dx,j]=min(distance);
        if dx>.5, continue, end
        ai=find(isfinite(acc(:,k))); ta=(ai-1)/fs-entry; aa=acc(ai,k);
        [b,a]=butter(4,18/(rates(k)/2)); aa=filtfilt(b,a,aa);
        tl=tt(:,j); yl=yy(:,j); ok=isfinite(tl)&isfinite(yl);
        if nnz(ok)<100, continue, end
        tl=tl(ok); yl=yl(ok); use=tl>=-2.5 & tl<=dur+3.5;
        if nnz(use)<80 || any(diff(tl(use))>.12), continue, end
        % Filter the complete common recording before cropping its edges.
        dt=.01;
        grid=(ceil(max(ta(1),tl(1))/dt)*dt:dt:floor(min(ta(end),tl(end))/dt)*dt)';
        if isempty(grid)||grid(1)>-2.25||grid(end)<dur+2.25, continue, end
        ag=interp1(ta,aa,grid); yg=interp1(tl,yl,grid);
        qt=(-.65:dt:dur+1.25)';
        [b,a]=butter(3,[1 8]/(1/dt/2));
        af=filtfilt(b,a,ag); yf=filtfilt(b,a,yg);
        % Double integration in the frequency domain, with zero DC.
        N=numel(grid); f=(0:N-1)'/(N*dt); f=min(f,1/dt-f);
        F=fft(af); F(1)=0; f(1)=1;
        ub=real(ifft(-F./(2*pi*f).^2));
        [bh,ah]=butter(2,.45/(1/dt/2));
        ub=ub-filtfilt(bh,ah,ub); yf=yf-filtfilt(bh,ah,yf);
        B=interp1(grid,ub,qt+lags'); v=interp1(grid,yf,qt);
        v=v-mean(v); B=B-mean(B,1);
        curves(:,end+1)=((v'*B)./sqrt(sum(v.^2)*sum(B.^2,1)))'; %#ok<AGROW>
    end
end
pairs=size(curves,2);
assert(pairs>0,'No simultaneous sensor pairs in %s.',las);
p=median(curves,2); [~,pk]=max(abs(p));
signedR=p(pk); lag=lags(pk);
assert(isfinite(signedR),'No finite correlation peak in %s.',las);
end
