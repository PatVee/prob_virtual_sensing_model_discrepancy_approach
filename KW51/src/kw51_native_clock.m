function t=kw51_native_clock(channel,start)
% Time in seconds on the strain acquisition clock.
n=size(channel.tdata,1);
t=(double(channel.sdn(:))-start)*86400;
if isscalar(t)
    t=t+(0:n-1)'/double(channel.fs);
end
assert(numel(t)==n && all(isfinite(t)) && all(diff(t)>0),'Invalid acquisition timestamps.');
end
