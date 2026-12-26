function G=gb_cutoff_model(root,F)
% GB_CUTOFF_MODEL  Restore the 25 Hz cutoff of the no-motion comparison.
% The change in near restraint moves mode 79 across the cutoff. The support
% comparison preceding the 79-mode study developed a new strain scale with
% just the modes below Nyquist. Only 2022 trains are used here.
sel=F.natHz<=F.sc.dynamic_max_frequency_Hz;
assert(nnz(sel)>0 && all(sel([F.sc.bending_mode_fe_index F.sc.torsion_mode_fe_index])));
G=F;
G.tag=nnz(sel); G.natHz=F.natHz(sel);G.modeIndices=F.modeIndices(sel);
G.G=F.G(:,sel);G.G(1:7,:)=G.G(1:7,:)/F.scale;G.P=F.P(:,sel);
G.omega=F.omega(sel,:);G.zeta=F.zeta(sel,:);G.aa=false;
for h=1:numel(F.dev)
    p=bw4_input(root,F.dev(h));B=gtBasis(G,p,false);
    z=reshape(B{1}(:,G.ref,:),[],8)*G.trainN;
    G.devScale(h)=z'*p.reference_strain_microstrain(:)/(z'*z);
end
G.scale=median(G.devScale); G.G(1:7,:)=G.scale*G.G(1:7,:);
% There is no incremental bearing term in this reference fit.
G.Z=zeros(89,2); G.mu=zeros(10,1);
end
