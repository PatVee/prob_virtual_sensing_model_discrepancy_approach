function gb_diagnostics(cfg,A)
% GB_DIAGNOSTICS  Separate controls for the corrected 79-mode predictions.
% All three controls retain the modal correction. The no-motion model is
% refitted. The residual-transfer and prior checks condition on fitted loads.
runs=string({A.event}).'; targets=string({A.target}).';
labels=string(cfg.c.target_labels(:)); cols=cfg.c.target_model_indices(:);
response=table; movement=table; transfer=table; summary=table;
folders=["Two","Three"];
for nb=2:3
    folder=fullfile(cfg.results,folders(nb-1));
    d=load(fullfile(folder,'M079.mat'),'F');F=d.F;
    [x,ix]=sort(F.x(:));
    for id=cfg.ev'
        f=load(fullfile(folder,'predictions','M079',id+".mat"),'t','P','noBearing','noBearingCutoff');
        p=f.P{1}; base=f.noBearing;assert(p.modalCorrection && base.modalCorrection);
        paper=base;
        if ~isempty(f.noBearingCutoff),paper=f.noBearingCutoff;end
        assert(base.priorVariant==0 && ~any(base.bearingMean));
        t=A(runs==id & targets==labels(1)).x(:);
        peak=max(abs(p.increments_mm(:,3:4)),[],1);
        crossing=max(abs(interp1(f.t,p.increments_mm(:,3:4),t)),[],1);
        sample=[NaN NaN];
        if nb==2
            % The point compared in the paper is 0.86 s from train entry.
            [~,j]=min(abs(f.t-.86));
            sample=abs([p.increments_mm(j,3)/p.increments_mm(j,4),p.pooled_mm(j,1)/p.pooled_mm(j,2)]);
        end
        movement=[movement;table(nb,id,peak(1),peak(2),peak(1)/peak(2),crossing(1)/crossing(2),...
            sample(1),sample(2),'VariableNames',{'Bearings','Event','PeakB2_mm','PeakB3_mm',...
            'PeakRatio','CrossingPeakRatio','RatioAt086','EqualVarianceRatioAt086'})]; %#ok<AGROW>
        for k=find(runs==id)'
            g=targets(k); xx=A(k).x(:);y=A(k).meas(:);j=find(labels==g);
            if ~isempty(j)
                z=interp1(f.t,[p.raw(:,cols(j)) p.strain_mean(:,cols(j))],t);
                rmse=sqrt(mean((z-y).^2,1));
                transfer=[transfer;table(nb,id,g,rmse(1),rmse(2),rmse(1)-rmse(2),...
                    'VariableNames',{'Bearings','Event','Gauge','Before_uE','After_uE','Gain_uE'})]; %#ok<AGROW>
            else
                % Compare the two refits on the same station grid. Each
                % predicted profile is evaluated at its own near-centre peak.
                [~,mid]=min(abs(xx-mean(x)));grid=interp1(x,eye(numel(x)),xx);
                trial={paper,p,base}; coverage=zeros(1,3);rmse=coverage;
                for u=1:3
                    q=trial{u};M=q.("disp_"+g+"_mean");D=q.("disp_"+g+"_sd");
                    pred=interp1(f.t,M(:,ix),t)*grid';sd=interp1(f.t,D(:,ix),t)*grid';
                    [~,loc]=max(abs(pred(:,mid)));
                    residual=pred(loc,:)'-y;rmse(u)=sqrt(mean(residual.^2));
                    coverage(u)=100*mean(abs(residual)<=cfg.c.interval_z*sd(loc,:)');
                end
                response=[response;table(nb,id,g,coverage(1),coverage(2),rmse(1),rmse(2),...
                    paper.modes,coverage(3),rmse(3),'VariableNames',{'Bearings','Event','Girder',...
                    'CoverageZero_pct','CoverageFitted_pct','RMSEZero_mm','RMSEFitted_mm',...
                    'ZeroModes','CoverageZero79_pct','RMSEZero79_mm'})]; %#ok<AGROW>
            end
        end
    end
    m=movement(movement.Bearings==nb,:);s=transfer(transfer.Bearings==nb,:);
    r=response(response.Bearings==nb,:);
    assert(height(s)==96 && height(m)==24 && height(r)==39);
    summary=[summary;table(nb,mean(r.CoverageZero_pct),mean(r.CoverageFitted_pct),...
        mean(s.Before_uE),mean(s.After_uE),nnz(m.PeakRatio>1),median(m.PeakRatio),...
        r.ZeroModes(1),mean(r.CoverageZero79_pct),...
        'VariableNames',{'Bearings','CoverageZero_pct','CoverageFitted_pct','BeforeTransfer_uE',...
        'AfterTransfer_uE','NPeakB2Greater','MedianPeakRatio','ZeroModes','CoverageZero79_pct'})]; %#ok<AGROW>
end
writetable(response,fullfile(cfg.results,'GB23_BearingCoverage.csv'));
writetable(transfer,fullfile(cfg.results,'GB23_ResidualTransfer.csv'));
writetable(movement,fullfile(cfg.results,'GB23_Movements.csv'));
writetable(summary,fullfile(cfg.results,'GB23_Controls.csv'));
disp(summary);
end
