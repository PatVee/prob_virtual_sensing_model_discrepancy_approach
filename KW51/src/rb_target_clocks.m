function clock=rb_target_clocks(packet)
% Use acquisition metadata only for projection; no target amplitudes enter inference.
t=packet.t(:);
raw=load(packet.raw,'predat_d');
native=kw51_native_clock(raw.predat_d,packet.start);
td=native(native>=t(1) & native<=t(end));
assert(~isempty(td),'No displacement timestamps inside passage %s.',packet.id);
fc=min(.8,.4*double(raw.predat_d.fs));
clock=struct('times',{{t,t,td,td}},'cutoffs',[10,10,fc,fc]);
end
