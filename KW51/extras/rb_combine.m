function f=rb_combine(f,d,k,c,track)
% Add a common shift. All strain rows and relative bearing movement are preserved.
f.common_shift_mm=k.gain*d.center-f.mean(:,6);
f.mean(:,6:7)=f.mean(:,6:7)+f.common_shift_mm;
f.datum_design=k.gain*d.h;f.datum_cov=d.cov;f.datum_noise=k.(['rms_' track]);
f.relative_noise=c.relative_noise;
end
