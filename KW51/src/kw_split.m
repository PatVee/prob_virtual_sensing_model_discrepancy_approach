function split = kw_split(inputs)
%KW_SPLIT Assign the four reserved passages by timestamp before accessing targets.
% The remaining matched passages are labelled chronologically.
event = string({inputs.event_id})';
expected = "traindata_"+["20191224_170117";"20200111_171313"; ...
    "20200112_081124";"20200112_171159"];
assert(numel(event)==20 && issorted(event) && numel(unique(event))==20,...
    'KW51:Split','Expected 20 distinct, chronologically ordered Desiro matches.');
[found,evalRows] = ismember(expected,event);
assert(all(found) && isequal(evalRows(:),[6;18;19;20]),...
    'KW51:Split','Missing or out-of-sequence evaluation crossings. Verify the campaign files.');
devRows = setdiff((1:20)',evalRows,'stable');
role = strings(20,1);
role(evalRows) = "E"+(1:4)';
role(devRows) = "D"+(1:16)';
track = strings(20,1); peaks = zeros(20,1); axles = peaks;
for j=1:20
    g = inputs(j).G;
    track(j) = g.track;
    peaks(j) = numel(g.peaks);
    axles(j) = numel(g.times);
end
assert(nnz(axles==12)==18 && nnz(axles==24)==2 && ...
    isequal(axles(evalRows),[24;12;12;12]) && ...
    isequal(track(evalRows),["B";"A";"A";"A"]) && nnz(track(devRows)=="B")==1, ...
    'KW51:Split','Unexpected formation or track in the matched set.');
bogies = axles/2;
split = table(role,event,track,peaks,axles,bogies);
end
