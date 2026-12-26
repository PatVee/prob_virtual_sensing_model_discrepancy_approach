function kw51_relative_output(root,run,study)
% Displacement extension of the frozen full-span placement study.
% Recover the signed longitudinal displacement dABLC - dABLA, in mm.

% Reuse the operators rebuilt by this same core run. No second solve is needed.
assert(strcmp(run,fullfile(root,'results')));
blue=load(fullfile(run,'blueprint_modal_bank.mat'));
field=load(fullfile(study,'fullfield_bank.mat'),'grid','modal0','phi','protected','frequency');
data=load(fullfile(run,'operators.mat'),'four','J','h0','h2');
base=data.four;j=data.J;
assert(isequal(base.xgrid(:),field.grid(:)));
grid=field.grid(:);
relH0=base.H0(:,7,:)-base.H0(:,6,:);relH2=base.H2(:,7,:)-base.H2(:,6,:);
relJ=j(7,:)-j(6,:);assert(isequal(relJ,[0 0 -1 1]));
rel0=data.h0(:,7,:,:)-data.h0(:,6,:,:);
rel2=data.h2(:,7,:,:)-data.h2(:,6,:,:);
% Align eigenvector signs with the strain bank and verify the five
% common recovery rows and the frequencies before projecting displacement.
p=blue.output_modes(1:5,1:6,1); ref=field.phi(field.protected,:);
sgn=sign(sum(p.*ref,1));relErr=vecnorm(p.*sgn-ref)./vecnorm(ref);
freqErr=max(abs(blue.frequency_Hz(1:6,1)-field.frequency(:))./field.frequency(:));
assert(max(relErr)<1e-4&&freqErr<1e-5);
relPhi=(blue.output_modes(7,1:6,1)-blue.output_modes(6,1:6,1)).*sgn;
out=fullfile(study,'layout_responses');if ~isfolder(out),mkdir(out);end
save(fullfile(out,'relative_output.mat'),'grid','relH0','relH2','relJ','rel0','rel2','relPhi','relErr','freqErr','-v7');
fprintf('Checked six modal output signs, relative strain error %.3g and frequency error %.3g\n',max(relErr),freqErr);
end
