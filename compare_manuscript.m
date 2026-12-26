function report=compare_manuscript(bridge)
%COMPARE_MANUSCRIPT Compare regenerated values with published rounded numbers.
% Run at the release root after a full run. Nothing is written or fitted.
% Examples: compare_manuscript('KW51'), compare_manuscript('GB').
% Checks are strictly for reporting. No analysis calls this script.
bridge=validatestring(bridge,{'KW51','GB'});root=fileparts(mfilename('fullpath'));
out=fullfile(root,bridge,'results');
read=@(name)readtable(fullfile(out,name),'TextType','string','VariableNamingRule','preserve');
report=table;
if strcmp(bridge,'KW51')
    T=read('Table_02_correlations.csv');
    add("Table 2",T{:,2:end},[.259 .200 .027 .023 .076 .353 .852 .832;...
        .201 .213 .035 .024 .055 .776 .849 .783],.00051);
    T=read('Table_03_median_NRMSE_pct.csv');
    add("Table 3 (percentage points)",T{:,2:end},...
        [17.44 13.59 13.60 5.21 5.19;50.42 31.81 31.82 25.35 25.55],.0051);
    T=read(fullfile('placement','Table1_layouts.csv'));
    add("Table 1 (microstrain)",T{:,{'track_A_ue','track_B_ue'}},...
        [7.12 7.84;8.06 7;4.82 4.24;1.30 1.27;.79 .82;.52 .52;.39 .40],.0051);
    T=read('Table_04_CS_NRMSE_pct.csv');
    assert(isequal(T.Method,["CS";"CS";"CS";"Proposed";"Proposed"]) && ...
        isequal(T.BearingsWithFittedMovement,[0;2;4;2;4]));
    add("Table 4 (percentage points)",T{:,3:4},...
        [16.03 55.65;14.55 32.48;5.56 24.86;13.59 31.81;5.21 25.35],.005);
    T=read('Table5_dynamic_NRMSE_pct.csv');
    add("Table 5 (percentage points)",T{ismember(T.DynamicModes,[0 6 100]),2:end},...
        [5.79 4.48 28.47 25.35;6.68 5.52 27.18 24.33;7.43 6.38 27.17 22.83],.0051);
else
    T=read('StaticCheck.csv');T=T(T.Model=="Combined",:);
    add("Table 6 (mm and GN m^2)",T{:,{'Midspan_mm','EquivalentEI_GNm2'}},[1.601 5.739],.00051);
    T=read('Shaker.csv');T=T(T.Model=="Combined",:);
    add("Updated frequencies (Hz)",T{:,{'Bending_Hz','Torsion_Hz'}},[6.535 8.761],.00051);
    add("Shaker MAC",T{:,{'MAC_B','MAC_T'}},[.9991 .9985],.000051);
    T=sortrows(read('GB23_Controls.csv'),'Bearings');
    add("Deflection coverage (percentage points)",T{:,{'CoverageZero_pct','CoverageFitted_pct'}},...
        [45.5 81.6;44.9 81.5],.051);
    add("Strain RMSE (microstrain)",T{:,{'BeforeTransfer_uE','AfterTransfer_uE'}},...
        [10.05 6.73;10.27 5.89],.0051);
    T=read('GB23_Synchronous.csv');
    q=zeros(2,2);
    for b=2:3
        r=T(T.Bearings==b,:);assert(height(r)==39);
        q(b-1,:)=[mean(r.Clock_RMSE_mm) mean(r.Aligned_RMSE_mm)];
    end
    add("Synchronous RMSE (mm)",q,[2.531 1.108;2.557 1.181],.00051);
end
disp(report);
if any(~report.WithinRounding)
    warning('BridgePackage:Difference','Inspect the checks outside the rounding tolerance. Verify data versions, splits, numerical convergence and MATLAB release.');
end
    function add(label,actual,paper,tolerance)
        assert(isequal(size(actual),size(paper)) && all(isfinite(actual(:))),'Unexpected shape or invalid values for %s.',label);
        e=max(abs(actual(:)-paper(:)));
        report=[report;table(label,numel(actual),e,tolerance,e<=tolerance,...
            'VariableNames',{'Quantity','Values','MaxAbsDifference','Tolerance','WithinRounding'})];
    end
end
