function kw_sens_axles(g,here)
% Repeat inference after changing one or more axle positions or counts.
o=fullfile(here,'axles');if ~isfolder(o),mkdir(o);end
rows=1:4;
a=load(fullfile(g,'prepared.mat'),'P','evalIdx','dev','ev','dm','ids','split','archives');
b=load(fullfile(g,'operators.mat'),'blue','four','h0','h2','J');
    test=a.evalIdx;dev=a.dev;h=load(fullfile(here,'inputs','calibration.mat'));c=h.c;dc=h.dc;
 assert(isempty(intersect(dev,test)) && isequal(sort(string(c.dev(:))),sort(a.ids(dev))));
 prefix=o;
 dates=a.ids(test);stage=tempname;mkdir(stage);clean=onCleanup(@()rmdir(stage,'s'));
 catalog=kw51bearingio.catalog(fullfile(fileparts(g),'data'),stage,cellstr(dates));
 P=a.P(test);
 for j=1:numel(P)
    k=test(j);p=P{j};assert(strcmp(catalog(j).event_id,p.id));
    p.disp=[];p.raw=catalog(j).path;p.isEval=true;
    if isempty(p.scoreKin)
       % Restore the original scoring window by using the archived masks below.
       p.scoreKin=p.kin;
    end
    e=rb_design(p,b.four,b.J,b.h0,b.h2);
    assert(max(abs(e.H-a.ev{k}.H),[],'all')<1e-8 && max(abs(e.Z-a.ev{k}.Z),[],'all')<1e-7,'Geometry mismatch');
    P{j}=p;
 end
 kw_axle_replay(P,prefix,b.blue,b.four,b.J,b.h0,b.h2,c,dc,rows);
 clear clean
 assert(isfile(fullfile(prefix,'passage_medians.csv')));
 M=readtable(fullfile(prefix,'passage_medians.csv'),'TextType','string','VariableNamingRule','preserve');
 matched=M(M.("case")=="matched",:);err=zeros(height(matched),1);
 r=readtable(fullfile(g,'scores.csv'),'TextType','string');
 for ii=1:height(matched)

        role=string(a.split.role(a.ids==matched.event(ii)));
        v=r.control_nrmse(r.model=="Four"&r.target==matched.target(ii)&r.event==role);
    err(ii)=abs(v-matched.nrmse(ii));
 end
 fprintf('Matched axle baseline difference %.10g\n',max(err));
 assert(max(err)<1e-6,'Matched control failed');
 save(fullfile(prefix,'audit.mat'),'err','test','dev','dates','c','dc');
end
