function gb_references(cfg)
% Derive passage speed and entry from rail strains, then prepare A031/B053.
out=cfg.results; dest=fullfile(out,'permitted_inputs');
if ~isfolder(dest), mkdir(dest); end
names=cellstr(string(cfg.c.measured_reference_channels(:))');
for id=[cfg.dev;cfg.ev]'
    fprintf('Preparing %s\n',id);
    z=bw_prepare_raw_event(cfg.A,char(id),cfg.pre,out,names);
    assert(all(string(z.flags)=="ok") && all(isfinite(z.Y),'all'),'Invalid reference channel in %s.',id);
    p=struct('event',char(id),'time_s',z.time(:),'entry_s',z.entry,'speed_m_s',z.speed,...
        'reference_names',{names},'reference_strain_microstrain',z.Y,...
        'contains_protected_target_measurements',false);
    save(fullfile(dest,id+".mat"),'-struct','p','-v7');
end
end
