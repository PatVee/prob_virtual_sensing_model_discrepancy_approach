function [times,audit]=kwc_identify_axles(t,c)
% Ordered geometry matching, NOT a peak-count-to-axle-count conversion.
% Conditional Desiro interpretation; this does not independently identify type.
% Distances: original official FE simulate_trainpassage.m. Coupled-unit pitch
% is fitted (76..82 m), not treated as a measured dimension.
if nargin<2,c=struct();end
if ~isfield(c,'auto_axle_max_missing'),c.auto_axle_max_missing=0;end
assert(ismember(c.auto_axle_max_missing,[0 1]),'Invalid missing-axle policy.');
t=double(t(:));assert(numel(t)>=11 && all(isfinite(t)) && all(diff(t)>0), ...
 'KW51:AxleMetadata','Too few or invalid rail candidates for geometry matching.');
d0=[0;2.3;18.6;20.9;26.1;28.4;44.7;47;52.2;54.5;70.8;73.1];
best=[];bestScore=Inf;
for units=1:4
 n=12*units;
 if numel(t)<n-c.auto_axle_max_missing || numel(t)>n+2,continue;end
 d=repmat(d0,units,1);u=repelem((0:units-1)',12);u=u(:);
 % For one unit, repelem(scalar,12) is a ROW in MATLAB. Force a column
 % before addition, otherwise implicit expansion creates a 12-by-12 matrix.
 template=d+78.3*u;
 assert(isequal(size(template),[n 1]),'KW51:InternalShape','Axle template must be an N-by-1 vector.');
 for first=1:min(3,numel(t))
  for last=max(first+1,numel(t)-2):numel(t)
   v0=template(end)/(t(last)-t(first));tau=t-t(first);
   for v=v0*linspace(.96,1.04,9)
    [ii,jj]=orderedMatch(v*tau,template);
    for iteration=1:3
     if numel(ii)<n-c.auto_axle_max_missing,break;end
     X=[ones(numel(ii),1),tau(ii),.5*tau(ii).^2];
     if units>1,X=[X,-u(jj)];end %#ok<AGROW>
     coef=X\d(jj);pitch=78.3;if units>1,pitch=coef(4);end
     pos=coef(1)+coef(2)*tau+.5*coef(3)*tau.^2;
     [ii,jj]=orderedMatch(pos,d+pitch*u);
    end
    if numel(ii)<n-c.auto_axle_max_missing || numel(t)-numel(ii)>2 || ...
      isempty(jj) || jj(1)~=1 || jj(end)~=n,continue;end
    X=[ones(numel(ii),1),tau(ii),.5*tau(ii).^2];
    if units>1,X=[X,-u(jj)];end %#ok<AGROW>
    if rank(X)<size(X,2),continue;end
    coef=X\d(jj);r=X*coef-d(jj);pitch=78.3;if units>1,pitch=coef(4);end
    velocity=coef(2)+coef(3)*tau;
    if min(velocity)<8 || max(velocity)>44.44 || abs(coef(3))>.8 || pitch<76 || pitch>82,continue;end
    rmse=sqrt(mean(r.^2));
    if rmse>.35 || max(abs(r))>.7,continue;end
    score=mean((r/.35).^2)+3*(numel(t)-numel(ii))+5*(n-numel(ii));
    if score<bestScore
     bestScore=score;best=struct('n',n,'ii',ii,'jj',jj,'coef',coef, ...
      'pitch',pitch,'first',first,'rmse',rmse,'max_error',max(abs(r)), ...
      'd',d,'u',u,'residual_m',r);
    end
   end
  end
 end
end
assert(~isempty(best),'KW51:AxleMetadata', ...
 ['No complete, admissible Desiro timing pattern: geometry RMSE <=0.35 m, ' ...
  'maximum error <=0.7 m, at most two extra candidates; missing-axle policy=%d. ' ...
  'Candidate count alone is not train formation evidence.'],c.auto_axle_max_missing);
b=best;times=nan(b.n,1);times(b.jj)=t(b.ii);missing=find(isnan(times));
for j=missing'
 target=b.d(j)+b.pitch*b.u(j)-b.coef(1);
 % Stable positive root of v*t + a*t^2/2 = distance.
 dt=2*target/(b.coef(2)+sqrt(b.coef(2)^2+2*b.coef(3)*target));
 times(j)=t(b.first)+dt;
end
assert(all(diff(times)>0),'KW51:AxleMetadata','Reconstructed timing is not ordered.');
audit=struct('method','ordered geometry match, conditional on Desiro MS08', ...
 'candidate_count',numel(t),'axle_count',b.n,'matched_candidate_indices',b.ii, ...
 'matched_axle_indices',b.jj,'unmatched_candidate_indices',setdiff((1:numel(t))',b.ii), ...
 'inferred_axle_indices',missing,'geometry_rmse_m',b.rmse, ...
 'geometry_max_error_m',b.max_error,'geometry_residual_m',b.residual_m, ...
 'speed_reference_time_s',t(b.first),'rail_speed_m_s',b.coef(2),'rail_acceleration_m_s2',b.coef(3), ...
 'fitted_unit_pitch_m',b.pitch,'score',bestScore, ...
 'independent_train_identity_verified',false, ...
 'timing_uncertainty_propagated',false);
end

function [ii,jj]=orderedMatch(x,d)
% Dynamic programming with extra-observation and missing-axle penalties.
assert(isvector(x) && isvector(d),'KW51:InternalShape','Matching inputs must be vectors.');
x=x(:);d=d(:);
% Evaluate independent cells on each anti-diagonal in one operation.
% Match/extra/missing priority and arithmetic match the supplied scalar recurrence.
n=numel(x);m=numel(d);C=inf(n+1,m+1);P=zeros(n+1,m+1,'uint8');
C(:,1)=(0:n)'*3;C(1,:)=(0:m)*5;P(2:end,1)=2;P(1,2:end)=3;
for diagonal=2:n+m
    i=(max(1,diagonal-m):min(n,diagonal-1))';j=diagonal-i;
    at=i+1+j*(n+1);gap=x(i)-d(j);
    match=C(at-n-2)+(gap/.35).^2;match(abs(gap)>1)=Inf;
    [C(at),choice]=min([match,C(at-1)+3,C(at-n-1)+5],[],2);
    P(at)=uint8(choice);
end
i=n;j=m;ii=[];jj=[];
while i>0 || j>0
 k=P(i+1,j+1);
 if k==1,ii(end+1,1)=i;jj(end+1,1)=j;i=i-1;j=j-1; %#ok<AGROW>
 elseif k==2,i=i-1;
 else,j=j-1;
 end
end
ii=flipud(ii);jj=flipud(jj);
end
