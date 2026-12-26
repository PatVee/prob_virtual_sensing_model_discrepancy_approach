function V=kw51_validation_packet(file,E,kin,labels)
% Open the actual withheld readings after prediction, on their acquisition clocks.
obs=kw51_score_observations(file,E);
V=struct('labels',{labels},'native_time',{cell(4,1)},'native_truth',{cell(4,1)}, ...
    'native_score_mask',{cell(4,1)},'validation_cutoff_Hz',nan(4,1));
start=kin(2)-1;
finish=kin(2)+116.316/kin(1)+max(E.rail_offsets_s)+2;
for k=1:4
    if isempty(obs{k}),continue;end
    o=obs{k};t=o.time(:);y=o.truth(:);
    good=t>=start & t<=finish & isfinite(y);
    if nnz(good)<8 || max(y(good))==min(y(good)),continue;end
    V.native_time{k}=t;V.native_truth{k}=y;V.native_score_mask{k}=good;
    V.validation_cutoff_Hz(k)=o.cutoff;
end
end
