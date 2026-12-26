function q=kwmo_newmark(force,dt,frequency_Hz,zeta)
% Average acceleration Newmark at zero initial force and state, written
% as the equivalent time-invariant second-order recurrence per oscillator.
w=2*pi*frequency_Hz(:)'; c=2*w.*zeta(:)'; k=w.^2;
assert(size(force,2)==numel(k) && all(force(1,:)==0));
a0=4/dt^2;a1=2/dt;
den=[k+a0+a1*c;2*(k-a0);k+a0-a1*c];
q=zeros(size(force));
for j=1:size(q,2)
 q(:,j)=filter([1 2 1],den(:,j)',force(:,j));
end
end
