function [covRows, gain, rr] = kw916_blocks(delta, cfg)
% delta has dimensions [pair, time, channel]. Equal empirical weights.
[n, nt, channels] = size(delta);
covRows = zeros(channels,3,nt);
gain = zeros(channels,3,nt);
rr = zeros(nt,1);
for it = 1:nt
    values = reshape(delta(:,it,:),n,channels);
    centered = values - mean(values,1);
    cross = (centered' * centered(:,1:3)) / n;
    ref = cross(1:3,:);
    rr(it) = cfg.reference_noise_sigma_microstrain^2 + ...
        cfg.cov_ridge*max(trace(ref)/3,1e-12) + 1e-12;
    covRows(:,:,it) = cross;
    gain(:,:,it) = cross / (ref + rr(it)*eye(3));
end
end
