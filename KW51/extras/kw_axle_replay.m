function kw_axle_replay(passages,out,blue,four,J,h0,h2,cal,gain,rows)
% Perturb matched layouts with this run's frozen development fit and FE bases.
predDir=fullfile(out,'predictions');if ~isfolder(predDir),mkdir(predDir);end
if isempty(rows),rows=1:numel(passages);end
cases={'matched','omit_one','omit_fixed_total','extra_one','extra_fixed_total', ...
    'single_axle_minus_070','single_axle_plus_070', ...
    'train_minus_035','train_plus_035','train_minus_070','train_plus_070'};

for i=rows
    p=passages{i}; n=numel(p.at);
    assert(p.isEval && isempty(p.disp),'An evaluation packet contains development data.');
    if isfile(fullfile(predDir,[p.id '.mat'])), continue;end
    [caseId,axle]=trials(n,cases);
    tau=p.at(:)-p.at(1); k=p.kin;
    vr=k(1)+k(4)*(p.at(1)-k(2));
    dist=vr*tau+.5*k(4)*tau.^2;
    mu=zeros(numel(p.t),4,numel(caseId));
    ruleESS=zeros(numel(caseId),2);
    partial=char(fullfile(predDir,[p.id '.partial']));
    done=0; if isfile(partial),load(partial,'-mat','done','ruleESS','mu');end
    for j=done+1:numel(caseId)
        if mod(j,10)==1,fprintf('%s layout %d of %d\n',p.id,j,numel(caseId));end
        layout=makeLayout(dist,cases{caseId(j)},axle(j));
        e=rb_design(p,four,J,h0,h2,layout);
        f=kw_replay_predict(e,cal);
        % The absolute datum uses the blueprint H and the same restraint fields.
        datumBase=rb_design(p,blue,J,[],[],layout);
        e.H=datumBase.H;
        d=kw_replay_datum(e);
        if j==1
            d0=rb_datum(e);assert(max(abs(d0.center-d.center))<1e-6,'Datum mismatch');
        end
        ruleESS(j,:)=[f.ess d.ess];
        f=rb_combine(f,d,gain,cal,p.track);
        mu(:,:,j)=f.mean(:,4:7);
        if mod(j,10)==0
            done=j;save([partial '.mat'],'mu','done','ruleESS','-v7.3','-nocompression');
            movefile([partial '.mat'],partial,'f');
        end
    end
    meanPred=mu;
    packet=struct('caseId',caseId,'cases',{cases},'axle',axle,'time_s',p.t,'mean',meanPred,'ESS',ruleESS);
    tmp=fullfile(predDir,[p.id '_temp.mat']);save(tmp,'-struct','packet','-v7');movefile(tmp,fullfile(predDir,[p.id '.mat']));
    if isfile(partial),delete(partial);end
    fprintf('Froze %d axle-layout predictions for %s.\n',numel(caseId),p.id);
end
% Open withheld histories only after all evaluation means have been saved.
if all(cellfun(@(pp)isfile(fullfile(predDir,[pp.id '.mat'])),passages))
 scoreTrials(passages,predDir,out,cases);
end
end

function [id,axle]=trials(n,cases)
id=[];axle=[];
for k=1:numel(cases)
    switch cases{k}
        case {'omit_one','omit_fixed_total','single_axle_minus_070','single_axle_plus_070'}
            positions=(1:n)';
        case {'extra_one','extra_fixed_total'}
            positions=(3:2:n)'; % first axle of the bogie following each gap
        otherwise
            positions=NaN;
    end
    id=[id;repmat(k,numel(positions),1)]; axle=[axle;positions]; %#ok<AGROW>
end
end

function layout=makeLayout(d,name,j)
n=numel(d);assert(mod(n,2)==0 && all(diff(d)>0),'Invalid matched axle layout.');
owner=ceil((1:n)'/2);
switch name
    case 'matched'
        layout=[]; return
    case {'omit_one','omit_fixed_total'}
        d(j)=[];owner(j)=[];
    case {'extra_one','extra_fixed_total'}
        d=[d(1:j-1);(d(j-1)+d(j))/2;d(j:end)];
        owner=[owner(1:j-1);owner(j);owner(j:end)];
    case 'single_axle_minus_070'
        d(j)=d(j)-.70;
    case 'single_axle_plus_070'
        d(j)=d(j)+.70;
    case 'train_minus_035'
        d=d+.35;
    case 'train_plus_035'
        d=d-.35;
    case 'train_minus_070'
        d=d+.70;
    case 'train_plus_070'
        d=d-.70;
    otherwise
        error('Unknown axle-layout case: %s',name);
end
weight=ones(size(owner));
if any(strcmp(name,{'omit_fixed_total','extra_fixed_total'}))
    count=accumarray(owner,1,[n/2 1]);
    weight=2./count(owner);
end
layout=struct('distance',d,'weight',full(sparse((1:numel(owner))',owner,weight,numel(owner),n/2)));
end

function scoreTrials(P,predDir,out,cases)
labels={'sgBD1718C','sgBD2324C','dABLA','dABLC'};
rawRows=cell(0,11); perEvent=cell(0,8);
for i=1:numel(P)
    p=P{i};f=load(fullfile(predDir,[p.id '.mat']));
    obs=kw51_score_observations(p.raw,struct('time_s',p.t,'strain_start_sdn',p.start));
    entry=p.scoreKin(2);
    finish=entry+116.316/p.scoreKin(1)+max(p.oldOffsets)+2;
    for j=1:numel(labels)
        o=obs{j};assert(~isempty(o),'Missing withheld %s in %s.',labels{j},p.id);
        mask=o.time(:)>=entry-1 & o.time(:)<=finish & isfinite(o.truth(:));
        y=o.truth(mask);y=y(:);span=max(y)-min(y);
        assert(numel(y)>=8 && span>0,'Invalid scoring window for %s %s.',p.id,labels{j});
        m=reshape(f.mean(:,j,:),numel(f.time_s),[]);
        m=rb_project(m,f.time_s,o.time(mask),o.cutoff);
        assert(all(isfinite(m(:))),'Prediction unavailable within the original scoring window.');
        rmse=sqrt(mean((m-y).^2,1)).'; nr=rmse/span;
        base=nr(f.caseId==1);assert(isscalar(base),'Expected one matched layout.');
        delta=nr-base;
        for h=1:numel(f.caseId)
            rawRows(end+1,:)={p.id,p.track,numel(p.at),labels{j},cases{f.caseId(h)}, ...
                f.axle(h),numel(y),span,rmse(h),nr(h),delta(h)}; %#ok<AGROW>
        end
        for h=1:numel(cases)
            sel=f.caseId==h;
            perEvent(end+1,:)={cases{h},labels{j},p.id,nnz(sel),median(nr(sel)), ...
                median(delta(sel)),min(delta(sel)),max(delta(sel))}; %#ok<AGROW>
        end
    end
end
summary=cell(0,9);
for h=1:numel(cases)
    for j=1:numel(labels)
        sel=strcmp(perEvent(:,1),cases{h}) & strcmp(perEvent(:,2),labels{j});
        a=cell2mat(perEvent(sel,4:8));
        summary(end+1,:)={cases{h},labels{j},size(a,1),sum(a(:,1)),median(a(:,2)), ...
            median(a(:,3)),nnz(a(:,3)>0),min(a(:,4)),max(a(:,5))}; %#ok<AGROW>
    end
end
kw51_write_csv(fullfile(out,'perturbation_scores.csv'),{'event','track','matched_axles', ...
    'target','case','selected_axle_1based','n_samples','measured_range','rmse', ...
    'nrmse','paired_delta_nrmse'},rawRows);
kw51_write_csv(fullfile(out,'passage_medians.csv'),{'case','target','event','alternatives', ...
    'nrmse','delta','best_delta','worst_delta'},perEvent);
kw51_write_csv(fullfile(out,'summary.csv'),{'case','target','n','trials','median_nrmse', ...
    'median_paired_delta','worsened','min_delta','max_delta'},summary);
fprintf('Axle-identification sensitivity scores: %s\n',out);
end
