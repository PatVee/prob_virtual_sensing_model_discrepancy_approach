function g20_fit(model,out,events,datum,cal,dc,tag)
% Same four-bearing likelihood as rb_tracked_run. Retain all 916 pairs.
names={'sgBD1718C','sgBD2324C','dABLA','dABLC'};
for j=1:numel(events)
    e=events{j};p=e.p;nq=numel(e.q);id=p.id;stem=[id tag];
    d=kw51_pair_design(id,model,e.q,numel(p.at));
    assert(isequal(sort(double(d.order),1),repmat((1:916)',1,8)));
    kwpe_save_mat(fullfile(out,[stem '_design.mat']),d);
    clockData=rb_target_clocks(p);
    mult=[repmat(cal.scale,1,5),1,1];
    EE=struct('time_s',p.t(:),'track',p.track,'rail_offsets_s',p.at(:)-p.at(1),'rail_first_time_s',p.at(1));
    persistent lastKey lastDelta
    if ~isequal(lastKey,{id,p.kin,p.at}) || strcmp(tag,'_Four')
    lastDelta=kwmo_modal_delta(model.bank,EE,struct('kinematics',p.kin),model.config,repelem(d.paired_bogies,1,2),model.samples,...
        'PointsPerCycle',model.config.points_per_cycle,'SampleIndices',(1:916)');
    lastKey={id,p.kin,p.at};
    end
    delta=lastDelta.*reshape(mult,1,1,7);
    X=cat(3,e.H,e.Z).*reshape(mult,1,7,1);
    xt=X(:,4:7,:);use4=~strcmp(tag,'_Two');if use4,xt(:,4,:)=xt(:,4,:)-xt(:,3,:);xt(:,3,:)=0;end
    mu=mean(cal.coeff,2);same=strcmp(cal.tracks,p.track);
    prior=[e.q(:);(mu+sum(cal.coeff(:,same),2))/(1+sum(same))];
    precision=blkdiag(4*eye(nq),cal.C\eye(size(cal.C)));
    like=1:10:numel(p.t);
    % Channel index runs fastest within each likelihood timestamp.
    R=reshape(permute(delta(:,like,1:3),[1 3 2]),916,[]);
    xr=reshape(permute(X(like,1:3,:),[2 1 3]),[],numel(prior));
    y=reshape(p.ref(like,:)',[],1);
    sig=repmat(reshape(cal.noise(1:3).^2,[],1),numel(like),1);
    if ismember(string(tag),["_Two","_Four"])
       active=like(e.active(like));T=rb_tracked_convergence(R,delta(:,active,4:7),sig,d.order,[24 48 96 192 384 768],names);
       writetable(T,fullfile(out,[stem '_convergence.csv']));
    end
    records=struct();loadRows=table();
    for M=[0 916]
        if M==916, idx=1:916; else, idx=d.order(1:M,1); end
        if M
            mr=mean(R(idx,:),1)';A=(R(idx,:)'-mr)/sqrt(M);
        else
            mr=zeros(size(y));A=zeros(numel(y),0);
        end
        S=A*A'+diag(sig);
        L=chol(S,'lower');
        if M>0
            singular=svd(A,'econ');
            rankA=nnz(singular>eps*max(size(A))*singular(1));
            eigenvalues=eig(S);
            conditioning=[numel(y),rankA,min(eigenvalues),max(eigenvalues)/min(eigenvalues)];
        end
        sx=L'\(L\xr);V=(precision+xr'*sx)\eye(numel(prior));
        meanState=V*(precision*prior+sx'*(y-mr));
        [q,Vq,ess,limits]=rb_bounded(meanState(1:nq),V(1:nq,1:nq));
        I=nq+1:numel(prior);link=V(I,1:nq)/V(1:nq,1:nq);
        state=[q;meanState(I)+link*(q-meanState(1:nq))];
        vb=V(I,I)-link*V(1:nq,I)+link*Vq*link';cov=[Vq,Vq*link';link*Vq,vb];
        beta=A'*(L'\(L\(y-mr-xr*state)));cross=A'*sx;
        rec=struct('time_s',p.t(:),'bogie_kN',200*q,'bearing_coefficients',state(I), ...
            'bogie_nominal_kN',200*e.q(:),'bogie_limits_kN',200*limits, ...
            'posterior_cov',cov,'quadrature_ess',ess,'raw_target_mean',zeros(numel(p.t),4));
        if M
            rec.conditioning=conditioning;
            rec.correlations=kw_posterior_correlations(A,L,sx,cov,nq,e.active(like));
        end
        for k=1:4
            if M
                h=reshape(delta(idx,:,k+3),M,[])';um=mean(h,2);B=(h-um)/sqrt(M);
            else
                um=zeros(numel(p.t),1);B=zeros(numel(p.t),0);
            end
            tx=reshape(xt(:,k,:),numel(p.t),[]);ts=clockData.times{k}(:);cut=clockData.cutoffs(k);
            raw=tx*state+um+B*beta;
            if use4 && k>=3,raw=raw+dc.gain*datum{j}.center;end
            rec.load_term{k}=rb_project(tx(:,1:nq)*q,p.t,ts,cut);rec.raw_target_mean(:,k)=raw;pred=rb_project(raw,p.t,ts,cut);
            if M
                bp=rb_project(B,p.t,ts,cut);
                sol=L\(A*bp');mv=max(0,sum(bp.^2,2)-sum(sol.^2,1)');
            else
                bp=zeros(numel(ts),0);mv=zeros(numel(ts),1);
            end
            xp=rb_project(tx,p.t,ts,cut)-bp*cross;
            residual=cal.noise(k+3);
            if use4 && k==3,residual=0;elseif use4 && k==4,residual=cal.relative_noise;end
            sd=sqrt(max(0,sum((xp*cov).*xp,2))+mv+residual^2);
            if use4 && k>=3
                ad=rb_project(dc.gain*datum{j}.h,p.t,ts,cut);
                sd=sd+sqrt(max(0,sum((ad*datum{j}.cov).*ad,2))+dc.(['rms_' p.track])^2);
            end
            if use4 && k>=3,rec.without_shift{k}=rb_project(raw-dc.gain*datum{j}.center,p.t,ts,cut);end
            rec.(names{k})=struct('t',ts,'mean',pred,'lower',pred-1.95996398454*sd,'upper',pred+1.95996398454*sd);
        end
        records.(sprintf('M%d',M))=rec;
        loadRows=[loadRows;table(repmat(string(id),nq,1),repmat(M,nq,1),(1:nq)',200*q,repmat(ess,nq,1), ...
            200*e.q(:),200*limits(:,1),200*limits(:,2), ...
            'VariableNames',{'event','pairs','bogie','posterior_mean_kN','quadrature_ess', ...
            'workshop_nominal_kN','posterior_q025_kN','posterior_q975_kN'})]; %#ok<AGROW>
    end
    save(fullfile(out,[stem '_predictions.mat']),'-struct','records','-v7');
    writetable(loadRows,fullfile(out,[stem '_loads.csv']));
end
end
