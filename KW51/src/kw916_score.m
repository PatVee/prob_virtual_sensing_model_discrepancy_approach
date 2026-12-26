function [scores,history] = kw916_score(V,t,meanResponse,paths,labels)
fs = 1/median(diff(t)); base = t>=0 & t<1;
scores = table(); history = struct();
for j = 1:4
    name = char(labels(j)); ts = V.native_time{j}(:);
    if isempty(ts) || ~isfinite(V.validation_cutoff_Hz(j)), continue; end
    y = V.native_truth{j}(:); keep = logical(V.native_score_mask{j}(:));
    raw = [meanResponse(:,j+3),double(paths(:,:,j))'];
    filtered = kw916_filter(raw,V.validation_cutoff_Hz(j),fs);
    native = interp1(t,filtered-median(filtered(base,:),1),ts);
    pred = native(:,1); band = 1.959963984540054*std(native(:,2:end),0,2);
    lo = pred-band; hi = pred+band;
    history.(name) = struct('time_s',ts,'measured',y,'predicted',pred, ...
        'lower95',lo,'upper95',hi,'score_mask',keep);
    y=y(keep); pred=pred(keep); lo=lo(keep); hi=hi(keep);
    span = max(y)-min(y); rmse = sqrt(mean((pred-y).^2)); R = corrcoef(y,pred);
    rec = table(string(name),numel(y),rmse,rmse/span,R(1,2),mean(y>=lo & y<=hi), ...
        mean(hi-lo)/span,mean(hi-lo+40*(max(lo-y,0)+max(y-hi,0)))/span, ...
        'VariableNames',{'target','n_timestamps','RMSE','NRMSE','r','coverage','width','NIS'});
    scores=[scores;rec]; %#ok<AGROW>
end
end
