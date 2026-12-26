function [T,Q]=kw_sens_compare(g,here)
% Score all dynamic comparisons on exactly the original native-clock masks.
o=fullfile(here,'dynamic');
read=@(fn)readtable(fn,'TextType','string');
a=load(fullfile(g,'prepared.mat'),'P','evalIdx','split');
W=read(fullfile(g,'curves.csv'));W=W(W.model=="Four",:);
S=read(fullfile(g,'scores.csv'));S=S(S.model=="Four",:);
T=table;P=table;Q=table;
names=["sgBD1718C","sgBD2324C","dABLA","dABLC"];
for j=1:4
 role="E"+j;p=a.P{a.evalIdx(j)};id=string(p.id);track=string(p.track);
 P=[P;read(fullfile(o,role+"_peaks.csv"))];
 prevH=cell(1,4);
 for N=[0 6 12 25 50 100]
   f=load(fullfile(o,role+"_N"+N+".mat"));
   assert(f.role==role&&id==f.id);
   for k=1:4
     target=names(k);ref=W(W.event==role & W.target==target,:);
     times=f.histClock{k}(:);targ=ref.time_s+p.kin(2);
     [d,ix]=min(abs(targ(:)-times(:)'),[],2);
     assert(all(d<1e-7) && numel(unique(ix))==height(ref));
     h=f.hist{k}(ix,:);y=ref.measured;span=max(y)-min(y);
     assert(span>0&&all(isfinite([h y]),'all')&&all(h(:,3)>=h(:,2)));
     rmse=sqrt(mean((h(:,1)-y).^2));nrmse=rmse/span;
     coverage=100*mean(y>=h(:,2)&y<=h(:,3));width=mean(h(:,3)-h(:,2))/span;
     meanChange=NaN;covChange=NaN;
     if N==0
        assert(max(abs(h-[ref.full ref.low ref.high]),[],'all')<1e-6);
        row=S(S.event==role & S.target==target,:);assert(abs(row.NRMSE-nrmse)<1e-7 && abs(row.coverage*100-coverage)<1e-5);
     elseif N>6
        meanChange=100*sqrt(mean((h(:,1)-prevH{k}(:,1)).^2))/span;
        covChange=f.change(k);
     end
     prevH{k}=h;
     T=[T;table(role,id,track,N,target,rmse,nrmse,coverage,width,meanChange,covChange)];
   end
 end
end
for target=names
 for N=[0 6 12 25 50 100]
    B=T(T.N==N & T.target==target,:);assert(height(B)==4);
    Q=[Q;table(target,N,median(B.nrmse)*100,mean(B.coverage),median(B.width)*100,median(B.meanChange),median(B.covChange), ...
      'VariableNames',{'target','N','new_error','new_coverage','new_width','new_diff','new_cov'})];
 end
end
Table5 = array2table(reshape(Q.new_error,6,4),'VariableNames',cellstr(names));
Table5=addvars(Table5,[0;6;12;25;50;100],'Before',1,'NewVariableNames','DynamicModes');
writetable(Table5,fullfile(g,'Table5_dynamic_NRMSE_pct.csv'));
writetable(T,fullfile(o,'scores_E1_E4.csv'));writetable(Q,fullfile(o,'comparison.csv'));
writetable(P,fullfile(o,'paired_peaks.csv'));
disp(Q(:,1:6));disp(T(T.target==names(1)|T.target==names(2),[1 4 5 7 8]));
disp(groupsummary(P,'channel','median','peak_ratio'));
end
