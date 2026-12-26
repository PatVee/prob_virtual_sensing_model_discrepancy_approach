function [R,S]=gb_plot_records(cfg)
% GB_PLOT_RECORDS  Rebuild Figures 18 and 19 from the new 79-mode predictions.
% Each measured target remains withheld until after all inference. The two
% and three bearing models must use the same samples and laser stations.
e = load(fullfile(cfg.results,'comparison.mat'),'A');
A = e.A;
events = string({A.event});
targets = string({A.target});
w = load(fullfile(cfg.results,'Weighing2025.mat'),'w');
weighed = w.w(:);
labels = ["A058";"A070";"B031";"B081";"BA";"BB"];
ids = ["2025_run04";"2025_run12";"2025_run22"];
branches = ["Two","Three"];
prep = jsondecode(fileread(fullfile(cfg.root,'config','preprocessing_config.json')));
models = cell(1,2);
for h=1:2
    m = load(fullfile(cfg.results,branches(h),'M079.mat'),'F');
    models{h} = m.F;
    assert(isequal(labels(1:4),string(m.F.c.target_labels(:))));
    assert(~m.F.c.target_measurements_used_in_inference);
end
F = models{1}; J = models{2};
assert(isequal(F.ev,J.ev) && isequal(F.dev,J.dev) && isequal(F.x,J.x));
assert(isequal(find(F.free(:))',[3 4]) && isequal(find(J.free(:))',[2 3 4]));
assert(isequal(F.c.target_model_indices(:),J.c.target_model_indices(:)));
col = F.c.target_model_indices(:);
[x,ord] = sort(F.x(:));
r.ids=ids; r.names=labels; r.weighed=weighed;
r.speed=zeros(3,1); r.exitTime=zeros(3,1); r.X=cell(6,3);
r.mu=zeros(8,3,2); r.qlo=r.mu; r.qhi=r.mu;
R=[r r]; S=struct([]); Q=table;
for i=1:numel(ids)
    id = ids(i);
    v = load(fullfile(cfg.results,'validation_targets',id+".mat"),'time','Y');
    assert(size(v.Y,2)==4);
    u = v.time(:);
    t = A(events==id & targets==labels(1)).x(:);
    n = numel(u);
    S(i).id=char(id); S(i).t=u; S(i).gauges=labels(1:4);
    S(i).curves=zeros(n,4,3,2);
    S(i).bearings=["BB at 1.0 m";"BA at 17.4 m";"BB at 17.4 m"];
    for h=1:2
        f = load(fullfile(cfg.results,branches(h),'predictions','M079',id+".mat"),...
            'id','t','entry','speed','P');
        assert(string(f.id)==id && numel(f.t)==n && max(abs(f.t(:)-u))<1e-8);
        [tc,exitTime] = bw4_gate(f.entry,f.speed,prep);
        assert(numel(tc)==numel(t) && max(abs(tc-t))<1e-8);
        R(h).speed(i) = 3.6*f.speed; R(h).exitTime(i) = exitTime;
        S(i).speed = 3.6*f.speed; S(i).exit = exitTime;
        for g=1:6
            label = labels(g);
            a = A(events==id & targets==label);
            assert(isscalar(a),'Missing validation record for %s / %s.',id,label);
            if g<=4
                block = [u v.Y(:,g) nan(n,4)];
                assert(max(abs(interp1(u,v.Y(:,g),t)-a.meas(:)))<1e-6);
            else
                xx=a.x(:);
                block=[xx a.meas(:) nan(numel(xx),4)];
                [~,mid]=min(abs(xx-mean(x)));
                X=interp1(x,eye(numel(x)),xx);
            end
            for b=1:2
                p=f.P{b};
                assert(p.modalCorrection==(b==1));
                if g<=4
                    y=[p.strain_mean(:,col(g)),p.strain_lo(:,col(g)),p.strain_hi(:,col(g))];
                else
                    % Evaluate predictions at their respective absolute midspan peaks.
                    % Only Figure 20 uses synchronous profiles throughout the crossing.
                    M=p.("disp_"+label+"_mean"); sd=p.("disp_"+label+"_sd");
                    pred=interp1(u,M(:,ord),t)*X'; spread=interp1(u,sd(:,ord),t)*X';
                    [~,ip]=max(abs(pred(:,mid)));
                    mu=pred(ip,:)'; width=models{h}.c.interval_z*spread(ip,:)';
                    y=[mu mu-width mu+width];
                end
                block(:,2+b)=y(:,1);
                if b==1, block(:,5:6)=y(:,2:3); end
            end
            assert(all(isfinite(block),'all'));
            R(h).X{g,i}=block;
        end
        for b=1:2
            p=f.P{b};
            R(h).mu(:,i,b)=p.load_mean_kN(:);
            R(h).qlo(:,i,b)=p.loadP025(:);
            R(h).qhi(:,i,b)=p.loadP975(:);
            Q=[Q;table(repmat(h+1,8,1),repmat(id,8,1),repmat(b==1,8,1),(1:8)',weighed,...
                p.load_mean_kN(:),p.loadP025(:),p.loadP975(:),'VariableNames',...
                {'Bearings','Event','Correction','Bogie','Static_kN','Mean_kN','P025_kN','P975_kN'})]; %#ok<AGROW>
        end
        U=f.P{1}.increments_mm;
        assert(isequal(size(U),[n 4]) && all(isfinite(U),'all'));
        if h==1
            assert(all(U(:,1:2)==0,'all'));
            S(i).curves(:,:,2:3,h)=reshape(U(:,3:4),n,1,2).*reshape(F.Z(col,:),1,4,2);
            direct=U(:,3:4)*F.Z(col,:)';
        else
            V=U(:,2:4);
            assert(max(abs(V*J.null(:)),[],'all')<1e-7);
            S(i).curves(:,:,:,h)=reshape(V,n,1,3).*reshape(J.Z3(col,:),1,4,3);
            direct=V*J.V*J.Z(col,:)';
        end
        err=max(abs(sum(S(i).curves(:,:,:,h),3)-direct),[],'all');
        assert(err<1e-6,'Signed contributions did not reproduce the net bearing term.');
    end
end
save(fullfile(cfg.results,'GB23_Plot.mat'),'R','S','-v7');
writetable(Q,fullfile(cfg.results,'GB23_RunLoads.csv'));
end
