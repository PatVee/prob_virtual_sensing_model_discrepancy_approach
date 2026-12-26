function ens = bw_shaker_ensemble(root)
%BW_SHAKER_ENSEMBLE Rebuild the 84 shaker states from the modal measurements.
T=readtable(fullfile(root,'data','shaker_modal_fits.csv'),'TextType','string');
accepted=ismember(lower(string(T.accepted)),["true","1"]);
T=T(accepted,:);
assert(height(T)==72,'The published analysis uses 72 accepted single-mode fits.');
base=T(T.shaker_acc_rms_m_s2==5,:);
for j=1:2
    rows=base.mode==j;
    ens.baseline.(sprintf('f%d_Hz',j))=median(base.frequency_Hz(rows));
    ens.baseline.(sprintf('zeta%d',j))=median(base.damping_ratio(rows));
end
states=table();
for year=[2024 2025]
    for level=[5 7.5 10]
        rows=T.year==year & T.shaker_acc_rms_m_s2==level;
        a=sortrows(T(rows & T.mode==1,:),'run');
        b=sortrows(T(rows & T.mode==2,:),'run');
        if year==2024
            [~,i,j]=intersect(a.run,b.run);  % joint measurement
        else
            [j,i]=ndgrid(1:height(b),1:height(a)); % independent at common level
            i=i(:);j=j(:);
        end
        n=numel(i); assert(n>0);
        block=table(repmat(year,n,1),repmat(level,n,1),a.run(i),b.run(j),...
            a.frequency_Hz(i),b.frequency_Hz(j),a.damping_ratio(i),b.damping_ratio(j),...
            ones(n,1)/(6*n),'VariableNames',{'year','level_m_s2','run1','run2',...
            'f1_Hz','f2_Hz','zeta1','zeta2','weight'});
        states=[states;block]; %#ok<AGROW>
    end
end
assert(height(states)==84 && sum(states.year==2024)==20 && abs(sum(states.weight)-1)<1e-10);
ens.states=states;
end
