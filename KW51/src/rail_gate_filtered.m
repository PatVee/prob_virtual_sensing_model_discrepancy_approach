function [G,status]=rail_gate_filtered(t,rails,energy)
% Input is the two zero-phase filtered channels on the attachment's 0.005 s clock.
G=struct('track','','ratio',NaN,'peaks',[]);status='';
[~,j]=max(energy);
tracks='AB';G.track=tracks(j);G.ratio=max(energy)/max(min(energy),realmin);
envelope=conv(abs(rails(:,j)),ones(3,1)/3,'same');m=median(envelope);
sig=1.4826*median(abs(envelope-m));ii=kw51_peaks(envelope,max(m+4*sig,.08*max(envelope)),12);
G.peaks=t(ii);if G.ratio<1.5,status='Ambiguous track energy';return;end
try
    [G.times,G.details]=kwc_identify_axles(G.peaks,struct('auto_axle_max_missing',0));
catch err
    if strcmp(err.identifier,'KW51:AxleMetadata'),status=err.message;return;end
    rethrow(err);
end
G.relative=reshape(envelope(ii(G.details.matched_candidate_indices)),[],1);
G.relative=G.relative/median(G.relative);
end
