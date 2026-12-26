function R=gb_modal_comparison(cfg,d)
% GB_MODAL_COMPARISON  Independent validation of bending and torsional modes.
% FE and ambient ordinates in this adaptation were digitised from Figure 7.14
% in S. R. Lorenzen (2023), doi:10.26083/tuprints-00026426. The transformed
% ordinates and derived comparison plot are distributed under CC BY-SA 4.0.
% https://creativecommons.org/licenses/by-sa/4.0/
% Compare at the nine published stations before rescaling for display.
fe=d.fe;ids=d.idx(:);hz=reshape(fe.freq(ids),[],1);c=fe.c;
assert(numel(ids)==2 && numel(unique(ids))==2 && all(isfinite(hz)));
assert(all(isfinite(d.mac(:))));
R.shakerMAC=d.mac(:);
% Nine measurement positions from the bridge end. BA = A9,A8,A7,A6.
% BB = A5,A4,A3,A2,A1. The FE x axis runs in the opposite direction.
x=[5.14 7.54 10.86 12.5 5.18 7.55 9.25 10.83 14.12]';
front=[ones(4,1);zeros(5,1)];
% Vertical PDF path coordinates, red SSI and blue FE. Remove the projected
% x,y axes using grid intersections and divide by the plotted vertical scale.
B=[192.416365 201.104984;155.662812 156.813795;117.178459 117.178459;
   114.911110 107.598477;163.416799 156.891681;116.416907 115.222654;
   94.435738 92.012617;78.797954 76.141175;54.160006 59.586066];
T=[138.432691 145.174160;116.434215 116.719797;90.281816 89.425070;
   87.296185 81.662429;161.279261 164.403356;158.795562 157.774389;
   148.004019 148.004019;133.551833 134.538390;97.819453 93.604954];
bv=(159.176338-133.309521)/.4;
B=(B-(133.309521-(x-5.14)*(133.309521-31.252859)/8.98+48.877812*front))/bv-1;
T=(T-(135.793220-(x-5.14)*(135.793220-66.405421)/8.98+33.240027*front))/((179.764212-135.793220));
ssi=[B(:,1) T(:,1)];publishedFE=[B(:,2) T(:,2)];
M=@(a,b)abs(sum(conj(a).*b,1)).^2./(sum(abs(a).^2,1).*sum(abs(b).^2,1));
freq=[6.73;8.99];
assert(max(abs(c.length_m-fe.observation_maps.x_dataset_m-fe.observation_maps.x_model_m))<1e-7);
A=fe.P(6*(fe.top(1,:)-1)+3,ids);D=fe.P(6*(fe.top(2,:)-1)+3,ids);
xx=c.length_m-x;
G=[interp1(fe.x(:),A,xx(1:4));interp1(fe.x(:),D,xx(5:9))];
R.frequencyAndShape=table(ids,hz,freq,100*(hz./freq-1),...
    M(G,ssi)',M(G,publishedFE)',M(publishedFE,ssi)',...
    'VariableNames',{'Mode','FE_Hz','Ambient_Hz','Error_pct','OurFE_SSI','OurFE_ThesisFE','ThesisFE_SSI'});
R.sensorPositions=x;R.ambientShapes=ssi;R.thesisShapes=publishedFE;R.ourShapes=G;
assert(all(isfinite([G(:);ssi(:);publishedFE(:)])));
assert(isequal(size(G),[9 2]));
% Map shaker offsets from the first bearing onto the axis in Lorenzen.
S=readtable(fullfile(cfg.root,'shaker_informed','data','stw_spatial_mode_shapes_2025.csv'),'TextType','string');
assert(height(S)==4 && all(ismember(S.girder,["A" "B"])));
Xq=c.bearing_x_m(1)+S.x_FE_m;
Sq=[S.mode1_STW S.mode2_STW]; Fq=zeros(4,2);
for g=1:2
    in=S.girder==char(64+g);assert(nnz(in)==2);
    Fq(in,:)=interp1(fe.x(:),fe.P(6*(fe.top(g,:)-1)+3,ids),Xq(in));
end
assert(max(abs(M(Fq,Sq)'-d.mac(:)))<1e-7);
R.shakerX=c.length_m-Xq;R.shakerShapes=Sq;R.shakerFE=Fq;R.shakerGirder=S.girder;
R.frequencyAndShape.ShakerMAC = R.shakerMAC;
writetable(R.frequencyAndShape,fullfile(cfg.results,'GB_ModalComparison.csv'));
save(fullfile(cfg.results,'GB_ShakerModes.mat'),'R','-v7');
end
