function gb_assess(cfg)
folders=["Two","Three"];
for folder=folders
    for m=cfg.counts
        files=fullfile(cfg.results,folder,'predictions',sprintf('M%03d',m),cfg.ev+".mat");
        assert(all(isfile(files)),'Complete prediction before evaluating targets.');
    end
end
w=gb_weights(cfg.A,2025);
save(fullfile(cfg.results,'Weighing2025.mat'),'w','-v7');
names=cellstr(string(cfg.c.measured_target_channels(:))');
labels=string(cfg.c.target_labels(:));
A=struct('event',{},'target',{},'x',{},'meas',{});
for id=cfg.ev'
    p=bw4_input(cfg.results,id);
    t=bw4_gate(p.entry_s,p.speed_m_s,cfg.pre);
    val=bw_prepare_validation_targets(cfg.A,char(id),cfg.pre,cfg.results,names,...
        p.speed_m_s,p.entry_s,p.time_s);
    assert(all(string(val.flags)=="ok") && all(isfinite(val.Y),'all'),...
        'Check target records in %s.',id);
    for j=1:4
        A(end+1)=struct('event',id,'target',labels(j),'x',t,...
            'meas',interp1(val.time,val.Y(:,j),t)); %#ok<AGROW>
    end
end
gb_prepare_laser(cfg);
data=load(fullfile(cfg.results,'Laser.mat'),'L');
for i=1:numel(data.L)
    a=data.L(i);
    A(end+1)=struct('event',string(a.event),'target',string(a.target),...
        'x',a.x(:),'meas',a.meas(:)); %#ok<AGROW>
end
assert(numel(A)==135,'Expected 96 withheld strain histories and 39 qualified laser profiles.');
save(fullfile(cfg.results,'comparison.mat'),'A','-v7');
two=gtScore(cfg.results,fullfile(cfg.results,'Two'),cfg.counts);
three=gtScore(cfg.results,fullfile(cfg.results,'Three'),cfg.counts);
for name=["Summary" "Records" "Loads" "Fits"]
    a=two.(name);b=three.(name);
    assert(height(a)==height(b));
    a.Bearings=2*ones(height(a),1);b.Bearings=3*ones(height(b),1);
    Q=[a;b];Q=movevars(Q,'Bearings','Before',1);
    label=name;if name=="Summary",label="Modes";end
    writetable(Q,fullfile(cfg.results,"GB23_"+label+".csv"));
    if name=="Summary"
        disp(Q(Q.Modes==79 & ismember(Q.Target,["Strain","Deflection","Bogie"]),1:10));
    end
end
gb_diagnostics(cfg,A);
end
