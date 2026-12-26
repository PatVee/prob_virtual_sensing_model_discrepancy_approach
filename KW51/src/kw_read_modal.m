function S = kw_read_modal(input,cfg)
%KW_READ_MODAL Check the complete, ordered set of joint measurement records.
expected = '660fafbd802ef22439fb186fe25fc6a79e5b2d5f733ddd0d75095209751a5d1f';
if endsWith(input,'.csv','IgnoreCase',true)
    S = kwmo_read_modal_samples(input,struct('frequency_Hz',zeros(6,1)));
else
    S = kw_read_tracking(input,expected);
end
assert(numel(S.sample_ids)==cfg.paired_count && ...
    isequal(S.fe_modes(:),cfg.modal_modes(:)) && issorted(string(S.sample_ids(:))), ...
    'KW51:Modal','Expected the 916 joint records for FE modes 1 to 6 in time order.');
if ~strcmpi(S.source_sha256,cfg.modal_source_sha256)
    value = kw_modal_fingerprint(S.sample_ids,S.frequency_Hz,S.damping_ratio);
    assert(strcmpi(value,expected),'KW51:ModalFile', ...
        'The measured records differ from the study. Verify timestamps, mode mapping and damping units.');
end
fprintf('KW51 | Verified joint tracking records from %s\n',input);
end
