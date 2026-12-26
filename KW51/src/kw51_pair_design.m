function design=kw51_pair_design(event,model,q0,nAxles)
% Per-passage streams isolate the load draws and the eight nested sample orders.
cfg=model.config;
seed=kwpe_seed(event,cfg.seed);
M=cfg.paired_count;
stream=RandStream('mt19937ar','Seed',mod(seed+10000,2^32));
design=struct('seed',seed,'modal_ids',{model.samples.sample_ids});
if isempty(q0)
    limits=cfg.load_bounds_kN(:)'/100;
    common=limits(1)+diff(limits)*rand(stream,M,1);
    loads=common.*exp(cfg.axle_relative_log_sd*randn(stream,M,nAxles));
    design.paired_loads_100kN=min(limits(2),max(limits(1),loads));
else
    centre=q0(:)';
    assert(2*numel(centre)==nAxles,'Two matched axles are required per bogie.');
    lo=.5*erfc(-(.6-centre)/(.5*sqrt(2)));
    hi=.5*erfc(-(2.2-centre)/(.5*sqrt(2)));
    u=lo+(hi-lo).*rand(stream,M,numel(centre));
    design.paired_bogies=centre-.5*sqrt(2)*erfcinv(2*u);
end
design.order=zeros(M,cfg.subset_repetitions,'uint16');
for k=1:cfg.subset_repetitions
    stream=RandStream('mt19937ar','Seed',mod(seed+30000+k-1,2^32));
    design.order(:,k)=uint16(randperm(stream,M)');
end
end
