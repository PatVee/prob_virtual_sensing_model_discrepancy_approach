function t=check_table4
%CHECK_TABLE4 Test results only. These values never enter the estimator.
g=fullfile(fileparts(mfilename('fullpath')),'results');
t=readtable(fullfile(g,'Table_04_CS_NRMSE_pct.csv'),'TextType','string');
h=readtable(fullfile(g,'CS','history_NRMSE_pct.csv'),'TextType','string');
assert(isequal(t.Method,["CS";"CS";"CS";"Proposed";"Proposed"]));
assert(isequal(t.BearingsWithFittedMovement,[0;2;4;2;4]));
assert(height(h)==16 && height(unique(h(:,{'Passage','Target'})))==16);
assert(isequal(unique(h.Passage),"E"+(1:4)'));
s=startsWith(h.Target,"sg"); assert(nnz(s)==8 && nnz(~s)==8);
x=h{:,{'CS0','CS2','CS4','Proposed2','Proposed4'}};
observed=[median(x(s,:),1)' median(x(~s,:),1)'];
assert(max(abs(observed-t{:,3:4}),[],'all')<1e-8,'Inconsistent aggregate and per-history scores.');
paper=[16.03 55.65;14.55 32.48;5.56 24.86;13.59 31.81;5.21 25.35];
disp(t);
assert(isequal(round(observed,2),paper),'KW51:Table4','Table 4 differs at two decimal places. Check the split, input versions and FE settings.');
fprintf('Table 4 passed. All ten medians agree at two decimal places.\n');
end
