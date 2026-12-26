function cfg=gb_preflight(cfg)
% Inventory required raw recordings and metadata by their public file names.
if ~isfolder(cfg.data)
    error('GB:NoData','Create %s and populate it as in README.md.',cfg.data);
end
if ~usejava('jvm'), error('GB:Java','Start MATLAB with the JVM enabled.'); end
cfg.pre=jsondecode(fileread(fullfile(cfg.root,'config','preprocessing_config.json')));
cfg.c=jsondecode(fileread(fullfile(cfg.root,'config','prediction_config.json')));
cfg.sc=jsondecode(fileread(fullfile(cfg.root,'config','discrepancy_config.json')));
events=jsondecode(fileread(fullfile(cfg.root,'config','event_sets.json')));
cfg.dev=compose("2022_run%02d",events.runs_2022(:));
cfg.ev=compose("2025_run%02d",events.runs_2025(:));
cfg.counts=[79 6 12 25 50 100];
cfg.stabil=fullfile(cfg.data,'Stabil');
cfg.A=bw_zip_index(cfg.data,fullfile(cfg.results,'archive_cache'));
names=string({cfg.A.members.name});
absent=strings(0,1);
for name=["sensors_bridge_LT_W21.csv","sensors_bridge_LT_W24.csv",...
        "protocol_WTD_22.csv","protocol_WTD_25.csv",...
        "weights_ICE_TD_2022.csv","weights_ICE_TD_2025.csv"]
    if ~any(strcmpi(name,names)), absent(end+1,1)=name; end %#ok<AGROW>
end
ids=[cfg.dev;cfg.ev];
for id=ids'
    prefix="LTW_ICETD_"+extractAfter(id,"run")+"_DT_"+extractBefore(id,"_")+"_";
    if sum(startsWith(names,prefix,'IgnoreCase',true))~=1
        absent(end+1,1)=prefix+"*.h5 (need exactly one)"; %#ok<AGROW>
    end
end
if sum(startsWith(names,"PLSW_ICETD_",'IgnoreCase',true)&contains(names,'_2025_'))<20
    absent(end+1,1)="PLSW_ICETD_*_DT_2025_*.h5";
end
for tag=["04" "12" "22"]
    prefix="PLSW_ICETD_"+tag+"_DT_2025_";
    if sum(startsWith(names,prefix,'IgnoreCase',true))~=1
        absent(end+1,1)=prefix+"*.h5 (needed for the example figures)"; %#ok<AGROW>
    end
end
stabilFiles=["ke_shell4","ke_beam","se_shell4","gaussq","ke_dkt","kelcs_beam",...
    "kelcs_shell4","q_dkt","selcs_shell4","sh_qs4","sh_t","trans_beam","trans_shell4","vtrans_solid"];
for fn=stabilFiles
    if isempty(dir(fullfile(cfg.stabil,'**',fn+".m")))
        absent(end+1,1)="Stabil/"+fn+".m"; %#ok<AGROW>
    end
end
for fn=["butter","filtfilt","fir1","kaiser","lsqnonlin","prctile"]
    if isempty(which(fn)), absent(end+1,1)="MATLAB function "+fn; end %#ok<AGROW>
end
if ~isempty(absent)
    fprintf(2,'GB input check in %s\n',cfg.data);
    fprintf(2,'  %s\n',absent);
    error('GB:MissingInput','Missing or ambiguous inputs. See GB/README.md. No predictions were made.');
end
ens=bw_shaker_ensemble(fullfile(cfg.root,'shaker_informed'));
fprintf('Found %d development trains, %d validation trains and %d shaker states.\n',...
   numel(cfg.dev),numel(cfg.ev),height(ens.states));
end
