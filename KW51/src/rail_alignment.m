function [newE,F,index]=rail_alignment(B,E,G)
% Hold formation, speed and acceleration at their rail-derived values.
% Profile only the rail location for each direction with the manuscript's
% reference-only load objective and axle parameterisation.
kw51_check_input(E);assert(strcmp(E.track,G.track),'Track selection disagrees across methods.');
newE=E;times=G.times(:);newE.rail_offsets_s=times-times(1);
newE.rail_first_time_s=times(1);newE.rail_relative_load=G.relative;
kw51_check_input(newE);
oldTimes=E.rail_first_time_s+E.rail_offsets_s(:);
[delta,index]=min(abs(oldTimes-times'),[],1);index=index(:);
assert(all(delta<.00251) && all(diff(index)>0),'KW51:Pairing', ...
    'Cannot reuse the prior design on the same physical axle crossings.');
acc=G.details.rail_acceleration_m_s2;
vr=G.details.rail_speed_m_s+acc*(times(1)-G.details.speed_reference_time_s);
refs=1:3;t=E.time_s(1:5:end);y=E.y_ref(1:5:end,:);[~,W]=kw51_force_map(B,refs,0);
best=Inf;calls=0;
for direction=[-1,1]
    [x,loss]=fminbnd(@(x)objective(x,direction),114,126,optimset('TolX',.005,'Display','off'));
    if loss<best
        best=loss;[~,kin]=objective(x,direction);
        F=struct('kinematics',kin,'rail_position_m',x,'objective',loss,'speed_at_first_rail',vr);
    end
end
F.alignment_calls=calls;
    function [s,kin]=objective(x,direction)
        calls=calls+1;travel=direction*((direction<0)*116.316-x);
        disc=vr^2+2*acc*travel;assert(disc>0,'Unreachable entry coordinate.');
        dt=2*travel/(vr+sqrt(disc));kin=[vr+acc*dt,times(1)+dt,direction,acc];
        H=kw51_basis(B,newE,t,kin,refs);[~,s]=kw51_load_fit(H,y,W);
    end
end
