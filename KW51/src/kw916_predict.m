function [pred, paths, loadStats, diagnostics] = kw916_predict(delta,idx,H,E,F,c)
% Use the selected pairs to refit the continuous hierarchical load posterior.
T = size(H,1); n = size(H,3); M = numel(idx);
mu = reshape(mean(delta,1),T,7);
[cross,gain,rr] = kw916_blocks(delta,c);
offset = mu; A = H;
K = zeros(n); b = zeros(n,1);
for it = 1:T
    h = reshape(H(it,:,:),7,n); g = gain(:,:,it);
    residual = E.y_ref(it,:)'-mu(it,1:3)';
    offset(it,:) = mu(it,:) + (g*residual)';
    A(it,:,:) = reshape(h-g*h(1:3,:),1,7,n);
    if mod(it-1,c.likelihood_time_stride)==0
        precisionH = (cross(1:3,:,it)+rr(it)*eye(3)) \ h(1:3,:);
        K = K + c.likelihood_power * precisionH' * h(1:3,:);
        b = b + c.likelihood_power * precisionH' * residual;
    end
end
for count = [8000,32000,128000]
    [samples,~,diagnostics] = kwcl_sample(K,b,c,double(F.seed)+17011, ...
        'Draws',count,'Warmup',max(4000,count/2));
    if diagnostics.passed, break; end
end
assert(diagnostics.passed,'Load-sampler diagnostics failed for %s at M=%d.',F.event_id,M);
q = reshape(permute(samples,[1 3 2]),[],n);
loadStats = struct('mean_kN',100*mean(q,1),'quantiles_kN',100*quantile(q,[.025 .5 .975],1));
pred = reshape(reshape(A,T*7,n)*mean(q,1)',T,7) + offset;
rng(double(F.seed)+27011,'twister');
S = c.posterior_draw_count;
% Common Gaussian variates and quantile positions across ensemble sizes.
z = randn(S,c.paired_count);
z = z(:,idx); z = (z-mean(z,2))/sqrt(M);
u = reshape(z*reshape(delta,M,T*7),S,T,7);
epsR = randn(S,T,3);
sigma = [repmat(c.reference_noise_sigma_microstrain,1,3), ...
    repmat(c.target_noise_sigma_microstrain,1,2),repmat(c.displacement_noise_sigma_mm,1,2)];
epsOut = randn(S,T,7).*reshape(sigma,1,1,7);
qDraw = q(randi(size(q,1),S,1),:);
paths = zeros(S,T,4,'single');
for it = 1:T
    g = gain(:,:,it);
    d = reshape(u(:,it,:),S,7);
    cond = d - (d(:,1:3)+reshape(epsR(:,it,:),S,3)*sqrt(rr(it)))*g' + reshape(epsOut(:,it,:),S,7);
    all = qDraw*reshape(A(it,:,:),7,n)' + offset(it,:) + cond;
    paths(:,it,:) = single(reshape(all(:,4:7),S,1,4));
end
end
