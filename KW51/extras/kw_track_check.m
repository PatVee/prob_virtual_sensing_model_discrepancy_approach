function kw_track_check(root,g,out)
%KW_TRACK_CHECK 29-record track-amplitude comparison in Section 2.3.
% This check is retrospective. It does not feed the D/E or layout fits.
ids=strip(readlines(fullfile(root,'extras','december_ids.txt')));
ids=ids(strlength(ids)>0);
assert(numel(ids)==29 && numel(unique(ids))==29 && all(startsWith(ids,"traindata_201912")));
scratch=tempname;mkdir(scratch);guard=onCleanup(@()rmdir(scratch,'s')); %#ok<NASGU>
catalog=kw51bearingio.catalog(fullfile(root,'data'),scratch,cellstr(ids));
P=kw51_prepare(catalog,out,false);
assert(isequal(string({P.event_id})',ids),'Check the December signal-quality cohort.');
blue=load(fullfile(g,'model_15.mat'));
labels={'sgBD1718C','sgBD2324C','dABLA','dABLC'};
events=table;
for j=1:numel(P)
    E=P(j).E;
    F=kw51_fit(blue,E,1:3,0);
    V=kw51_validation_packet(P(j).raw_file,E,F.kinematics,labels);
    t=V.native_time{1};assert(isequal(t,V.native_time{2}) && ~isempty(t));
    r=interp1(E.time_s(:),E.y_ref,t,'linear',NaN);
    r=r-median(r(t>=0&t<1,:),1,'omitnan');
    y=[V.native_truth{1} V.native_truth{2}];
    ok=V.native_score_mask{1}&V.native_score_mask{2}&all(isfinite([r y]),2);
    assert(any(ok));a=sqrt(mean(r(ok,:).^2,'all'));b=sqrt(mean(y(ok,:).^2,'all'));
    events=[events;table(ids(j),string(E.track),nnz(ok),a,b,b/a,'VariableNames',...
        {'event','track','common_samples','reference_rms_ue','target_rms_ue','ratio'})]; %#ok<AGROW>
end
writetable(events,fullfile(out,'passage_strain_ratios.csv'));
tracks=["A" "B"]; summary=table;
on=blue.xgrid>=0 & blue.xgrid<=116.316;
h=1e5*(blue.H0(on,1:5,:)+(120/3.6)^2*blue.H2(on,1:5,:));
for j=1:2
    ix=events.track==tracks(j);q=events.ratio(ix);
    a=sqrt(mean(h(:,1:3,j).^2,'all'));b=sqrt(mean(h(:,4:5,j).^2,'all'));
    summary=[summary;table(tracks(j),numel(q),median(q),min(q),max(q),a,b,b/a,...
        'VariableNames',{'track','passages','median_ratio','minimum','maximum',...
        'fe_reference_rms_ue','fe_target_rms_ue','fe_ratio'})]; %#ok<AGROW>
end
writetable(summary,fullfile(out,'track_strain_summary.csv'));disp(summary);
end
