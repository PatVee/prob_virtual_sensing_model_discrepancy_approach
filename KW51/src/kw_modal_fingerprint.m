function value = kw_modal_fingerprint(ids,f,z)
%KW_MODAL_FINGERPRINT Stable identity check for the six measured modes.
% Inputs follow FE order. The canonical records follow tracking order.
% Round to 1e-9 Hz and 1e-11 damping to ignore CSV formatting differences.
order = [1 2 3 5 4 6];
lines = cell(numel(ids),1);
for i=1:numel(ids)
    line = '';
    for k=order
        line = [line sprintf('%s,%d,%.0f,%.0f\n',ids{i},k, ...
            round(f(i,k)*1e9),round(z(i,k)*1e11))]; %#ok<AGROW>
    end
    lines{i} = line;
end
md = javaMethod('getInstance','java.security.MessageDigest','SHA-256');
md.update(typecast(uint8([lines{:}]),'int8'));
value = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
