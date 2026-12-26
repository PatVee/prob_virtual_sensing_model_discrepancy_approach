function R=gtScore(root,out,modes)
% Frozen validation of independently trained Garather Bach truncations.
% With = with modal correction, Without = refit omitting modal correction.
% Positive gain means lower error with correction. Resample complete runs
% so coincident gauges and laser profiles stay together in each replicate.
modes=modes(:);nm=numel(modes);
main=root;
d=load(fullfile(out,'M079.mat'),'F');F=d.F;c=F.c;
ev=string(F.ev(:));ne=numel(ev);
assert(ne==24 && numel(unique(ev))==ne && all(startsWith(ev,"2025_")));
assert(numel(F.dev)==12 && all(startsWith(F.dev,"2022_")) && ~c.target_measurements_used_in_inference);
% Require predictions for every requested combination before reading targets.
paths=strings(nm,ne);
for h=1:nm
    folder=fullfile(out,'predictions',sprintf('M%03d',modes(h)));
    paths(h,:)=fullfile(folder,ev'+".mat");
end
assert(all(isfile(paths),'all'),'One or more frozen predictions are missing.');
d=load(fullfile(main,'comparison.mat'),'A');A=d.A;
ae=string({A.event})';ag=string({A.target})';na=numel(A);
gn=[string(c.target_labels(:));"BA";"BB"];
[ok,ie]=ismember(ae,ev);[good,ig]=ismember(ag,gn);
assert(all(ok&good)&&na==135 && numel(unique(ae+"_"+ag))==na);
assert(isequal(accumarray(ig,1,[6 1]),[24;24;24;24;20;19]));
wt=load(fullfile(root,'Weighing2025.mat'),'w');w=wt.w;
[x,ord]=sort(F.x(:));assert(numel(x)==41 && all(diff(x)>0));
% Matched event bootstrap with 10,000 replicates. No global RNG changes.
seed=20261223;nb=10000;
draw=randi(RandStream('mt19937ar','Seed',seed),ne,nb,ne);
W=accumarray([repmat((1:nb)',ne,1),draw(:)],1,[nb ne]);
assert(all(sum(W,2)==ne));
S=table;E=table;U=table;T=table;
t0=cell(ne,1);speed=zeros(ne,1);entry=speed;
% Check paired cases against the 79-mode time grid first.
priority=[find(modes==79);find(modes~=79)]';
for h=priority
    n=modes(h);idx=[1 2];
    rm=nan(na,2);cv=rm;peak=rm;rev=false(na,2);
    qtot=nan(ne,2);qerr=qtot;step=qtot;lev=qtot;change=qtot;jr=qtot;
    for i=1:ne
        id=ev(i);f=load(paths(h,i),'id','speed','entry','t','P');
        assert(string(f.id)==id && isvector(f.t) && all(isfinite(f.t)));
        if n==79

            t0{i}=f.t(:);speed(i)=f.speed;entry(i)=f.entry;
        else
            assert(isequal(f.t(:),t0{i}) && abs(speed(i)-f.speed)<1e-9 && abs(entry(i)-f.entry)<1e-9);
        end
        u=t0{i};assert(all(diff(u)>0) && speed(i)>0);
        clock=A(ie==i & ig==1);t=clock.x(:);
        assert(all(diff(t)>0) && t(1)>=u(1) && t(end)<=u(end));
        for b=1:2
            p=f.P{idx(b)};assert(p.modalCorrection==(b==1) && numel(p.bearingMean)==10);q=p.load_mean_kN(:);
            assert(numel(q)==8 && all(isfinite(q)) && all(q>=c.load_lower_kN & q<=c.load_upper_kN));
            qtot(i,b)=sum(q);qerr(i,b)=sqrt(mean((q-w).^2));
            if isfield(p,'level'),lev(i,b)=p.level;end
            if isfield(p,'steps'),step(i,b)=p.steps;end
            if isfield(p,'jointRank'),jr(i,b)=p.jointRank;end
            if isfield(p,'change'),change(i,b)=p.change;end
            if isfield(p,'changes') && size(p.changes,2)>=4
                change(i,b)=p.changes(end,4);
                assert(change(i,b)<c.fixed_point_tolerance_kN,'Unsettled fixed point.');
            end
            for k=find(ie==i)'
                g=ag(k);j=ig(k);a=A(k);xx=a.x(:);y=a.meas(:);
                if j<=4
                    col=c.target_model_indices(j);assert(isequal(xx,t));
                    z=interp1(u,[p.strain_mean(:,col),p.strain_lo(:,col),p.strain_hi(:,col)],t);
                else
                    % Evaluate each prediction at its own absolute near-midspan
                    % peak using the frozen crossing and accepted laser stations.
                    [~,mid]=min(abs(xx-mean(x)));X=interp1(x,eye(numel(x)),xx);
                    M=p.("disp_"+g+"_mean");sd=p.("disp_"+g+"_sd");
                    m=interp1(u,M(:,ord),t)*X';s=interp1(u,sd(:,ord),t)*X';
                    [~,ip]=max(abs(m(:,mid)));peak(k,b)=t(ip);
                    mu=m(ip,:)';width=c.interval_z*s(ip,:)';z=[mu mu-width mu+width];
                    rev(k,b)=mu(mid)*y(mid)<0;
                end
                assert(all(isfinite([y z]),'all') && all(z(:,3)>=z(:,2)));
                rm(k,b)=sqrt(mean((z(:,1)-y).^2));cv(k,b)=100*mean(y>=z(:,2) & y<=z(:,3));
            end
        end
    end
    assert(all(isfinite([rm cv]),'all'),'Missing records.');
    E=[E;table(repmat(n,na,1),ae,ag,rm(:,1),rm(:,2),rm(:,2)-rm(:,1),cv(:,1),cv(:,2),...
        peak(:,1),peak(:,2),rev(:,1),rev(:,2),'VariableNames',{'Modes','Event','Target','With','Without','Gain',...
        'CoverageWith','CoverageWithout','PeakTimeWith','PeakTimeWithout','ReversedWith','ReversedWithout'})]; %#ok<AGROW>
    abserr=abs(qtot-sum(w));
    U=[U;table(repmat(n,ne,1),ev,speed*3.6,repmat(sum(w),ne,1),qtot(:,1),qtot(:,2),...
        abserr(:,1),abserr(:,2),qerr(:,1),qerr(:,2),'VariableNames',{'Modes','Event','Speed_kmh','Weighed_kN',...
        'TotalWith','TotalWithout','AbsoluteErrorWith','AbsoluteErrorWithout','BogieRMSEWith','BogieRMSEWithout'})]; %#ok<AGROW>
    T=[T;table(repmat(n,ne,1),ev,lev(:,1),lev(:,2),step(:,1),step(:,2),change(:,1),change(:,2),jr(:,1),jr(:,2),...
        'VariableNames',{'Modes','Event','LevelWith','LevelWithout','StepsWith','StepsWithout','ChangeWith','ChangeWithout',...
        'RankWith','RankWithout'})]; %#ok<AGROW>
    for name=["Strain" "Deflection" "Bogie" "Total" gn']
        if name=="Bogie" || name=="Total"
            unit="kN";v=qerr;if name=="Total",v=abserr;end
            cover=nan(ne,2);clusters=(1:ne)';
        else
            ix=ag==name;if name=="Strain",ix=ig<=4;elseif name=="Deflection",ix=ig>4;end
            unit="microstrain";if all(ig(ix)>4),unit="mm";end
            v=rm(ix,:);cover=cv(ix,:);clusters=ie(ix);
        end
        z=v(:,2)-v(:,1);den=W*accumarray(clusters,1,[ne 1]);
        num=W*accumarray(clusters,z,[ne 1]);
        boot=sort(num(den>0)./den(den>0));
        ci=interp1((1:numel(boot))',boot,1+(numel(boot)-1)*[.025 .975]);
        m=mean(v,1);cvr=mean(cover,1);gain=mean(z);
        S=[S;table(n,name,unit,numel(z),m(1),m(2),gain,ci(1),ci(2),100*gain/m(2),...
            nnz(z>0),nnz(z<0),nnz(z==0),cvr(1),cvr(2),'VariableNames',...
            {'Modes','Target','Unit','N','With','Without','Gain','Lower95','Upper95','GainPct',...
            'Wins','Losses','Ties','CoverageWith','CoverageWithout'})]; %#ok<AGROW>
    end
end
S=sortrows(S,'Modes');E=sortrows(E,'Modes');U=sortrows(U,'Modes');T=sortrows(T,'Modes');
assert(height(S)==10*nm && height(E)==na*nm && height(U)==ne*nm);
R=struct('Summary',S,'Records',E,'Loads',U,'Fits',T,...
    'BootstrapSeed',seed,'Replicates',nb,'Counts',modes);
save(fullfile(out,'Assessment.mat'),'R','-v7');
end
