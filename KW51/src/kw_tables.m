function kw_tables(out)
%KW_TABLES Reconstruct Tables 2 and 3 from per-passage fits and withheld data.
s = readtable(fullfile(out,'scores.csv'),'TextType','string');
curves = readtable(fullfile(out,'curves.csv'),'TextType','string');
m = load(fullfile(out,'prepared.mat'),'evalIdx','ids');
methods = ["Two","Four"];
rows = zeros(8,8);
for a=1:2
    for j=1:4
        id = m.ids(m.evalIdx(j));
        f = load(fullfile(out,id+"_"+methods(a)+"_predictions.mat"),'M916');
        q = curves(curves.event=="E"+j & curves.model==methods(a),:);
        lA = q(q.target=="dABLA",:);
        lC = q(q.target=="dABLC",:);
        assert(isequal(lA.time_s,lC.time_s),'Displacement timestamps disagree.');
        y = [lA.measured,lC.measured,lC.measured-lA.measured];
        x = [lA.full,lC.full,lC.full-lA.full];
        r = NaN(1,3);
        for b=1:3
            cc = corrcoef(y(:,b),x(:,b)); r(b) = cc(1,2);
        end
        rows(4*(a-1)+j,:) = [f.M916.correlations,r];
    end
end
vnames = {'LoadMovement','LoadRestraint','ModalLoad','ModalMovement',...
    'ModalRestraint','LeuvenA_r','LeuvenC_r','Relative_r'};
passage = repmat(("E"+(1:4))',2,1);
bearing_count = repelem([2;4],4);
writetable([table(passage,bearing_count),array2table(rows,'VariableNames',vnames)],...
    fullfile(out,'correlations_by_passage.csv'));
bearing_count = [2;4];
T2 = [table(bearing_count),array2table([median(rows(1:4,:),1);median(rows(5:8,:),1)],...
    'VariableNames',vnames)];
writetable(T2,fullfile(out,'Table_02_correlations.csv'));
response = ["Girder C strain";"Leuven displacement"];
modes = ["Blueprint","Two","Two","Four","Four"];
cols = {'Blueprint_full','Two_full','Two_refit','Four_full','Four_refit'};
t = zeros(2,5);
for j=1:5
    sel = s.model==modes(j);
    v = s.NRMSE;
    if ismember(j,[3,5]), v = s.control_nrmse; end
    for a=1:2
        k = sel & (startsWith(s.target,"sg")==(a==1));
        assert(nnz(k)==8 && all(isfinite(v(k))),'Missing target or score.');
        t(a,j) = 100*median(v(k));
    end
end
T3 = [table(response),array2table(t,'VariableNames',cols)];
writetable(T3,fullfile(out,'Table_03_median_NRMSE_pct.csv'));
disp(T2); disp(T3);
end
