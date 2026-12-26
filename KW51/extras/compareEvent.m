function R = compareEvent(out,branch,E,kin,B,S,cfg,H,baseLoads,axles,mult,mask)
% Shared static residual: exact nominal static field minus the static
% contribution of the nominal tracked modes. Add back either the sampled
% static modal response or its dynamic counterpart to that same residual.
% Rail branch uses its calibrated physical load field before datum adjustment.
t = E.time_s(:); modes = S.fe_modes; nm = numel(modes);
f0 = B.frequency_Hz(modes)'; freq = S.frequency_ratio.*f0;
phi = B.output_modes(:,modes).*mult(:);
step = min(median(diff(t))/4,1/(cfg.points_per_cycle*max([freq(:);f0(:)])));
ts = min(t(1),kin(2)-max(5,abs(min(B.xgrid))/kin(1)+2));
tt = linspace(ts,t(end),ceil((t(end)-ts)/step)+1)';
dt = tt(2)-tt(1); tau = E.rail_offsets_s(:)';
d = tt-kin(2); vr = kin(1)+kin(4)*(E.rail_first_time_s-kin(2));
x = kin(1)*d+.5*kin(4)*d.^2-(vr*tau+.5*kin(4)*tau.^2);
if kin(3)<0, x=116.316-x; end
assert(all(x(1,:)<min(B.xgrid) | x(1,:)>max(B.xgrid)));
tr = 1+strcmp(E.track,'B'); v2 = (kin(1)+kin(4)*d).^2;
force = zeros(numel(tt),nm,size(axles,2));
for a = 1:size(axles,2)
    g0=interp1(B.xgrid,B.modal_force0(:,modes,tr),x(:,a),'linear',0);
    g2=interp1(B.xgrid,B.modal_force2(:,modes,tr),x(:,a),'linear',0);
    force(:,:,a)=1e5*(g0+v2.*g2);
end
% Evaluate static modal loads directly at the output clock, including
% at grid boundaries. The project basis uses the same interpolation.
modBank=B; modBank.H0=B.modal_force0(:,modes,:); modBank.H2=B.modal_force2(:,modes,:);
statBasis=kw916_basis(modBank,E,t,kin,1:nm);
n=size(axles,1); nt=numel(t); nc=size(phi,1);
assert(n==916 && nnz(mask)>0 && size(axles,2)==numel(tau));
metric=nan(n,nc,5); names=string(B.labels(:)); units=[repmat("microstrain",5,1); "mm"; "mm"];
for first=1:12:n
    ii=first:min(first+11,n);
    F=reshape(reshape(force,[],numel(tau))*axles(ii,:)',numel(tt),nm,[]);
    Fs=reshape(reshape(statBasis,[],numel(tau))*axles(ii,:)',nt,nm,[]);
    base=reshape(reshape(H,[],size(baseLoads,2))*baseLoads(ii,:)',nt,nc,[]);
    for j=1:numel(ii)
        i=ii(j); w=2*pi*freq(i,:); z=S.damping_ratio(i,:);
        q=zeros(numel(tt),nm);
        % Bilinear transfer function of average-acceleration Newmark with
        % zero initial state. MATLAB filter runs its time loop in compiled code.
        for m=1:nm
            a0=4/dt^2; k=w(m)^2; c=4*z(m)*w(m)/dt;
            q(:,m)=filter([1 2 1],[a0+c+k,2*(k-a0),a0-c+k],F(:,m,j));
        end
        if i==1
            ref=kwmo_newmark(F(:,:,j),dt,freq(i,:),z);
            assert(all(vecnorm(q-ref)./max(vecnorm(ref),eps)<1e-7),'Newmark audit failed.');
        end
        sNom=Fs(:,:,j)./(2*pi*f0).^2;
        sDraw=Fs(:,:,j)./w.^2;
        qs=base(:,:,j)+(sDraw-sNom)*phi';
        dyn=base(:,:,j)+(interp1(tt,q,t,'linear')-sNom)*phi';
        pqs=max(abs(qs(mask,:)),[],1); pdyn=max(abs(dyn(mask,:)),[],1);
        rmsQS=sqrt(mean(qs(mask,:).^2,1)); rmsDiff=sqrt(mean((dyn(mask,:)-qs(mask,:)).^2,1));
        ratio=pdyn./pqs; ratio(pqs==0)=NaN;
        percent=100*rmsDiff./rmsQS; percent(rmsQS==0)=NaN;
        metric(i,:,:)=reshape([ratio;percent;rmsDiff;pqs;pdyn]',1,nc,5);
        if i==1
            example=table(t,logical(mask(:)),'VariableNames',{'time_s','active'});
            for ch=1:nc
                example.(names(ch)+"_qs")=qs(:,ch);
                example.(names(ch)+"_dynamic")=dyn(:,ch);
            end
            writetable(example,fullfile(out,branch+"_"+string(E.event_id)+"_draw1.csv"));
        end
    end
end
metricNames={'peak_ratio','relative_rms_pct','difference_rms','qs_peak','dynamic_peak'};
R=table(repmat(branch,nc,1),repmat(string(E.event_id),nc,1),repmat(string(E.track),nc,1), ...
    names,units,repmat(n,nc,1),sum(isfinite(metric(:,:,1)),1)', ...
    'VariableNames',{'branch','event','track','channel','unit','pairs','valid_peak_ratios'});
for m=1:numel(metricNames)
    R.(metricNames{m})=median(metric(:,:,m),1,'omitnan')';
end
save(fullfile(out,branch+"_"+string(E.event_id)+"_metrics.mat"),'metric','metricNames','names','units','dt','-v7');
end
