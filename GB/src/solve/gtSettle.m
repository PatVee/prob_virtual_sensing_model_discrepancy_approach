function [q0,it,change,trace]=gtSettle(F,H,Z,Y,R,variant,update)
% Solve the same fixed point using common inverse-transform uniforms to
% keep the sampled posterior mean smooth as loads change. Ordinary Gibbs
% estimation with the standard seeds is restored for both final passes.
c=F.c;F.common=true;centre=ones(8,1)*(c.load_lower_kN+c.load_upper_kN)/2;
beta=c.fixed_point_relaxation;trace=zeros(1500,9);it=0;
keep=c.gibbs_keep_iteration;burn=c.gibbs_burn_iteration;
seed=c.gibbs_seed;lo=c.load_lower_kN*ones(8,1);hi=c.load_upper_kN*ones(8,1);
opts=optimoptions('lsqnonlin','Display','off','FunctionTolerance',1e-7,...
    'FiniteDifferenceStepSize',1e-5,'StepTolerance',1e-7,'MaxIterations',22,...
    'MaxFunctionEvaluations',205,'OptimalityTolerance',1e-4,'OutputFcn',@stop);
q0=centre;
for j=1:14
    d=resid(q0);q0=q0+.50*d;
end
initial=q0;best=inf;xBest=q0;
for pass=1:5
    switch pass
        case 1
            q0=initial;
        case 2
            q0=centre;
            for j=1:3,d=resid(q0);q0=q0+d;end
        case 3
            % Start from the average of the transient iterates.
            qs=zeros(8,65);q0=initial;
            for j=1:65,d=resid(q0);q0=q0+.5*d;qs(:,j)=q0;end
            q0=mean(qs,2);
        case 4
            keep=c.gibbs_keep_final;burn=c.gibbs_burn_final;q0=xBest;
        case 5
            % A second deterministic uniform stream for Monte Carlo noise.
            keep=c.gibbs_keep_iteration;burn=c.gibbs_burn_iteration;
            seed=c.gibbs_seed+1;q0=xBest;
    end
    q0=lsqnonlin(@resid,q0,lo,hi,opts);
    d=resid(q0);change=norm(d,inf);
    fprintf('Trust region %d, %d calls, %d samples, scaled residual %.6g kN\n',pass,it,keep,change);
    if change<best,best=change;xBest=q0;end
    if change<c.fixed_point_tolerance_kN,q0=q0+d;return;end
end
error('The reference fixed point did not settle. Best residual %.6g kN.',best);
    function delta=resid(x)
        D=bw_joint_discrepancy_weighted(R,x'*1e3,[1 2],c);
        q=update(F,H,Z,Y,D,variant,seed,burn,keep);
        delta=beta*(q.mean-x);it=it+1;trace(it,:)=[norm(delta,inf) q.mean'];
    end
    function done=stop(~,info,~)
        done=isfield(info,'residual') && norm(info.residual,inf)<.75*c.fixed_point_tolerance_kN;
    end
end
