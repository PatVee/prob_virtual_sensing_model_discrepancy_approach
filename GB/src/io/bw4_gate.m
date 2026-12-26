function [t,exit_s]=bw4_gate(entry,v,prep)
% BWR_GATE  Common sample times in seconds from the leading axle's entry.
% The frozen rail timing and known axle spacing define the entire gate.
% No measured strain or laser peak is needed to choose its endpoints.
validateattributes(entry,{'numeric'},{'real','finite','scalar'});
validateattributes(v,{'numeric'},{'real','finite','scalar','positive'});
fs=double(prep.fs_output_Hz);span=double(prep.free_span_m);
offsets=double(prep.axle_offsets_m(:));
assert(isfinite(fs) && fs>0 && span>0 && all(isfinite(offsets)) && min(offsets)==0);
exit_s=(span+max(offsets))/v;
% The original clock raster is absolute. Never round OUTSIDE the crossing.
% Avoid dropping an exact boundary sample due to roundoff in 16.4 + 99.3.
a=fs*entry;b=fs*(entry+exit_s);tol=8*eps(max([1 abs(a) abs(b)]));
t=(ceil(a-tol):floor(b+tol))'/fs-entry;
assert(numel(t)>2 && t(1)>=-1e-9 && t(end)<=exit_s+1e-9,'Invalid crossing grid.');
end
