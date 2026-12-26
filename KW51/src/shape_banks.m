function B=shape_banks(modelRoot,counts,nominal)
if nargin<2,counts=50;end
if nargin<3
    tempFile=[tempname '.mat'];
    cleanupFile=onCleanup(@()remove_temp_bank(tempFile)); %#ok<NASGU>
    nominal=kwmo_build_modal_bank(modelRoot,tempFile,50);
end
counts=unique(counts(:)'); assert(all(counts==floor(counts)) && all(counts>0));
nModes=max(counts);
% Reassemble the blueprint and impose longitudinal locks exactly on Leuven A/C.
% Each state has an independent eigensolution up to the largest requested mode and unit-axle maps.
root=kwmo_setup(modelRoot);
original=pwd; cleanup=onCleanup(@()cd(original)); %#ok<NASGU>
cd(kw_fe_folder(root));
S=load('sensor_definition.mat');
[ok,ix]=ismember(nominal.labels(1:5),S.labels_s); assert(all(ok));
H=[S.Ss(ix,:)*1e6;S.Sd*1e3];
[K,M,T]=model_kw51(1,1,0,1,1,0,0,1,[]);
K=(K+K')/2; M=(M+M')/2; bearing=full(S.Sd*T);
% Exact coordinate elimination also works when a bearing row is a multipoint constraint.
[~,pivots]=max(abs(bearing),[],2); assert(numel(unique(pivots))==2);
masks={[],1,2,[1 2]}; x=nominal.xgrid(:); tracks={'A','B'};
for tr=1:2
    full0=xrail_2_P(tracks{tr},x,1,zeros(size(x)));
    full30=xrail_2_P(tracks{tr},x,1,30*ones(size(x)));
    force0{tr}=T'*full0; force2{tr}=T'*(full30-full0)/900; %#ok<AGROW>
end
B=nominal; B.counts=counts; B.ndof=size(K,1);B.sensorLabels=S.labels_a; B.stateNames={'free','lockA','lockC','lockAC'};
for k=1:4
    I=masks{k}; free=true(size(K,1),1);free(pivots(I))=false;
    Z=speye(size(K,1));Z=Z(:,free);
    if ~isempty(I)
        Z(pivots(I),:)=-sparse(bearing(I,pivots(I))\bearing(I,free));
        assert(norm(bearing(I,:)*Z,'fro')<1e-11);
    end
    [U,omega,~]=kwmo_solve_modes(Z'*K*Z,Z'*M*Z,nModes);
    B.stateDofs(k)=size(U,1);U=Z*U; psi=H*T*U; B.outputs(:,:,k)=psi;
    B.sensors(:,:,k)=S.Sa*T*U; B.frequencies(:,k)=omega/(2*pi);
    if k==1
        Ubase=U;
        for n=1:numel(counts)
            ix=1:counts(n); B.flexibility(:,:,n)=(psi(:,ix)./(omega(ix)'.^2))*(psi(6:7,ix)'/1000);
        end
        if any(counts==50),B.pointFlexibility50=B.flexibility(:,:,counts==50);end
    end
    B.modeOverlap(:,:,k)=abs(Ubase'*M*U).^2;
    adjoint=Z*((Z'*K*Z)\(Z'*T'*H'));
    for tr=1:2
        % Static modal expansion for this state. No sampled frequency/damping values.
        projected0=U'*force0{tr}; projected2=U'*force2{tr};
        for n=1:numel(counts)
            ix=1:counts(n); transfer=psi(:,ix)./(omega(ix)'.^2);
            B.grid0(:,:,tr,k,n)=(transfer*projected0(ix,:))';
            B.grid2(:,:,tr,k,n)=(transfer*projected2(ix,:))';
        end
        B.exact0(:,:,tr,k)=(adjoint'*force0{tr})';
        B.exact2(:,:,tr,k)=(adjoint'*force2{tr})';
    end
    fprintf('%d-mode and exact static maps complete for %s.\n',nModes,B.stateNames{k});
end
primary=find(counts==50,1);if isempty(primary),primary=numel(counts);end
B.shape0=B.grid0(:,:,:,:,primary);B.shape2=B.grid2(:,:,:,:,primary);
% Anchor all increments to the very same submitted quasi-static nominal maps.
for j=1:7
    den=norm(reshape(B.H0(:,j,:),[],1));
    err=B.exact0(:,j,:,1)-B.H0(:,j,:);
    assert(norm(err(:))<1e-4*den);
end
end

function remove_temp_bank(f)
if isfile(f),delete(f);end
end
