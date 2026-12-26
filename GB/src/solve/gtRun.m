function gtRun(root,out,counts,ids,updateStudy)
% Evaluate paired fits for each truncation. Inputs here are reference-only.
if nargin<4,ids=1:24;end
if nargin<5,updateStudy=false;end
for k=counts
    d=load(fullfile(out,sprintf('M%03d.mat',k)),'F');F=d.F;c=F.c;
    assert(k==F.tag && ~c.target_measurements_used_in_inference);
    dest=fullfile(out,'predictions',sprintf('M%03d',k));
    extraBaseline=k==79 && ~updateStudy && any(F.natHz>F.sc.dynamic_max_frequency_Hz);
    if extraBaseline,cutoff=gb_cutoff_model(root,F);end
    for i=ids
        id=F.ev(i);file=fullfile(dest,id+".mat");
        started=tic;p=bw4_input(root,id);t=p.time_s(:);speed=p.speed_m_s;entry=p.entry_s;
        y=p.reference_strain_microstrain;
        [B,C0,W]=gtBasis(F,p,true);assert(numel(C0(1).weights)==84);
        ti=1:c.likelihood_time_stride:numel(t);H=reshape(B{1}(ti,F.ref,:),[],8)*1e3;Z=kron(F.Z(F.ref,:),W(ti,:));
        jointRank=rank([H Z]);assert(jointRank==18);
        P=cell(1,2);noBearing=[];noBearingCutoff=[];tb=toc(started);
        % At 79 modes, refit once with the bearing motion set to zero.
        % This separate baseline keeps all modal discrepancy terms.
        % Repeat the historical 25 Hz baseline if its mode count differs.
        branches=1:(2+(k==79)+extraBaseline);
        if updateStudy, branches=1; end  % Optional four-model sensitivity.
        for b=branches
            model=F;
            if b==4
                clear C0 B
                model=cutoff;
                [B,C0,W]=gtBasis(model,p,true);
                H=reshape(B{1}(ti,model.ref,:),[],8)*1e3;
                Z=zeros(size(H,1),10);
            end
            variant=2;C=C0;
            if b==2,C=C(2:end);elseif b>=3,variant=0;end
            R=subset(C,ti,F.ref);
            % Scaled stopping test stays fixed as relaxation is reduced.
            % Level 7 denotes the safeguarded solution of the same root.
            changes=[];
            levels=[0 1 2 3 7];if b==2,levels=[0 1 7];end
            if (F.model==3 && k==79) || b>=3, levels=0:7;end
            if F.model==3 && k~=79,levels=[0 1 2 3 7];end
            if updateStudy, levels=0:4;end  % Historical convergence schedule.
            for level=levels
                eff=model;eff.accelerated=(level==7);scale=1;
                if level>0 && level<7
                    scale=0.5^level;
                    eff.c.fixed_point_max_iterations=90*2^(level-1);
                    if level>=4
                        scale=.5^(level-3);eff.c.fixed_point_max_iterations=90*2^(level-4);
                        eff.c.gibbs_keep_iteration=c.gibbs_keep_final;
                        eff.c.gibbs_burn_iteration=c.gibbs_burn_final;
                    end
                    eff.c.fixed_point_relaxation=scale*c.fixed_point_relaxation;
                    eff.c.fixed_point_tolerance_kN=scale*c.fixed_point_tolerance_kN;
                end
                [pred,~]=fit(eff,B,C,W,R,H,Z,ti,y,variant);
                changes(end+1,:)=[level pred.steps pred.change pred.change/scale]; %#ok<AGROW>
                if pred.change<eff.c.fixed_point_tolerance_kN,break;end
            end
            assert(pred.change<eff.c.fixed_point_tolerance_kN,'Unsettled fit for %s',id);
            pred.level=level;pred.changes=changes;pred.jointRank=jointRank;pred.modalCorrection=(b~=2);
            assert(all(isfinite([pred.strain_mean(:);pred.disp_BA_mean(:);pred.disp_BB_mean(:)])));
            pred.modes=model.tag;pred.strainScale=model.scale;
            if b>=3,pred.jointRank=rank(H);end
            if b==4
                noBearingCutoff=pred;
            elseif b==3
                noBearing=pred;
            else
                P{b}=pred;
            end
            clear R C
        end
        clear C0 B
        save(file,'id','t','speed','entry','P','noBearing','noBearingCutoff','k','-v7');
        if updateStudy
            fprintf('%03d %s %.1fs, %d steps, level %d, total %.2f kN\n',...
                k,id,toc(started),P{1}.steps,P{1}.level,sum(P{1}.load_mean_kN));
        else
            fprintf('%03d %s %.1fs basis %.1fs iter %d/%d lev %d/%d totals %.2f/%.2f\n',k,id,toc(started),tb,P{1}.steps,P{2}.steps,P{1}.level,P{2}.level,sum(P{1}.load_mean_kN),sum(P{2}.load_mean_kN));
        end
    end
end
end
function R=subset(C,ti,r)
R=C;
for k=1:numel(C)
    R(k).delta_basis={C(k).delta_basis{1}(:,ti,r,:),C(k).delta_basis{2}(:,ti,1:2,:),C(k).delta_basis{3}(:,ti,1:2,:)};
end
end

% Reference-only inference. The same Gibbs kernel is used for both layouts.
function [pred,G]=fit(F,B,C,W,R,H,Z,ti,y,variant)
% 0 zero movement, 1 deterministic 2022 mean, 2 uncertain 2022 prior.
c=F.c;r=F.ref;q0=repmat((c.load_lower_kN+c.load_upper_kN)/2,8,1);
Y=y(ti,:);cap=c.fixed_point_max_iterations;
trace=zeros(cap+2,9);
if F.accelerated
    [q0,it,change,trace]=gtSettle(F,H,Z,Y,R,variant,@update);
else
    for it=1:cap
        D=bw_joint_discrepancy_weighted(R,q0'*1e3,[1 2],c);
        q=update(F,H,Z,Y,D,variant,c.gibbs_seed,c.gibbs_burn_iteration,c.gibbs_keep_iteration);
        next=(1-c.fixed_point_relaxation)*q0+c.fixed_point_relaxation*q.mean;
        change=max(abs(next-q0));trace(it,:)=[change q.mean'];q0=next;
        if change<c.fixed_point_tolerance_kN,break;end
    end
    if change>=c.fixed_point_tolerance_kN,pred.steps=it;pred.change=change;G=[];return;end
end
for h=1:2
    if h==1
        D=bw_joint_discrepancy_weighted(R,q0'*1e3,[1 2],c);
    else
        G=bw_joint_discrepancy_weighted(C,q0'*1e3,r,c);
        D.mean={G.mean{1}(ti,r)};D.reference_precision=G.reference_precision(:,:,ti);
    end
    [q,u,L,V]=update(F,H,Z,Y,D,variant,c.gibbs_seed+99+h,c.gibbs_burn_final,c.gibbs_keep_final);
    trace(it+h,:)=[max(abs(q.mean-q0)) q.mean'];q0=q.mean;
end
pred.steps=it;pred.change=change;pred.trace=trace(1:it+2,:);
assert(size(q.samples,1)==c.gibbs_keep_final);
pred.loadP025=prctile(q.samples,2.5,1)';pred.loadP975=prctile(q.samples,97.5,1)';
pred.load_mean_kN=q.mean;pred.load_covariance_kN2=q.covariance;pred.load_time_indices=ti;
pred.priorVariant=variant;pred.bearingMean=u-L*q.mean;
pred.bearingCov=V+L*q.covariance*L';pred.loadBearingCov=-q.covariance*L';
pred.increments_mm=zeros(size(W,1),4);
pred.increments_mm(:,F.free)=W*reshape(pred.bearingMean,5,2)*F.V';
if variant==2 && F.model==2 && F.tag==79
    % Conditional moments with fixed loads and discrepancy. Change only
    % prior precision, from one variance per slide to a common variance.
    post=V\eye(10); adjust=eye(10)/mean(F.va)-F.Q0;
    common=(post+adjust)\(post*pred.bearingMean+adjust*F.mu);
    pred.pooled_mm=W*reshape(common,5,2);
end
pred.raw=reshape(reshape(B{1},[],8)*(1e3*pred.load_mean_kN)+kron(F.Z(1:7,:),W)*pred.bearingMean,numel(W(:,1)),7)+G.mean{1};
pred.joint=[q.covariance pred.loadBearingCov;pred.loadBearingCov' pred.bearingCov];
assert(min(eig((pred.joint+pred.joint')/2))>-1e-7);
assert(all(q.mean>=c.load_lower_kN & q.mean<=c.load_upper_kN));
keys={'strain','disp_BA','disp_BB'};cols={1:7,8:48,49:89};
for k=1:3
    no=size(B{k},2);mu=zeros(size(y,1),no);sd=mu;
    for j=1:size(y,1)
        h=reshape(B{k}(j,:,:),no,8)*1e3;br=reshape(B{1}(j,r,:),2,8)*1e3;
        z=kron(F.Z(cols{k},:),W(j,:));zr=kron(F.Z(r,:),W(j,:));
        gain=G.conditional_gain{k}(:,:,j);E=z-gain*zr;
        % Conditioning on reference residuals after BOTH load and
        % bearing effects avoids counting either response twice.
        M=h-gain*br-E*L;
        d=G.mean{k}(j,:)'+gain*(y(j,:)'-G.mean{1}(j,r)');
        mu(j,:)=(d+E*u+M*q.mean)';
        vv=sum((M*q.covariance).*M,2)+sum((E*V).*E,2);
        sd(j,:)=sqrt(max(vv',0)+G.conditional_variance{k}(j,:));
    end
    pred.([keys{k} '_mean'])=mu;pred.([keys{k} '_sd'])=sd;
    pred.([keys{k} '_lo'])=mu-c.interval_z*sd;pred.([keys{k} '_hi'])=mu+c.interval_z*sd;
end
end

function [q,u,L,V]=update(F,H,Z,Y,D,variant,seed,burn,keep)
% Gaussian bearing prior, analytically marginalised under the
% time-dependent likelihood. Only the eight loads require Gibbs draws.
c=F.c;n=size(Y,1);J=[H Z];Q=zeros(18);g=zeros(18,1);
for j=1:n
    A=J([j j+n],:);e=Y(j,:)'-D.mean{1}(j,:)';S=D.reference_precision(:,:,j);
    Q=Q+c.likelihood_power*(A'*S*A);g=g+c.likelihood_power*(A'*S*e);
end
Q=(Q+Q')/2;b=9:18;a=1:8;V=zeros(10);L=zeros(10,8);u=zeros(10,1);
if variant==2
    if F.model==3
        % Keep the diagonal prior in the two fitted directions.
        C=Q(b,b)+diag(1./F.va);rhs=g(b)+F.mu./F.va;
    else
        C=Q(b,b)+F.Q0;rhs=g(b)+F.Q0*F.mu;
    end
    R=chol(C);V=R\(R'\eye(10));
    L=V*Q(b,a);u=V*rhs;
elseif variant==1
    u=F.mu;
end
A=Q(a,a)-Q(a,b)*L;d=g(a)-Q(a,b)*u;
sampler=@gtGibbs;if isfield(F,'common') && F.common,sampler=@gtCommon;end
q=sampler(A,d,repmat(c.load_lower_kN,8,1),repmat(c.load_upper_kN,8,1),...
    'Seed',seed,'Burn',burn,'Keep',keep);
end
