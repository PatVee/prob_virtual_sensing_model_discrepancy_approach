function verify_package
%VERIFY_PACKAGE Verify the distributed files without bridge data or toolboxes.
% Checksums detect missing or changed files. User inputs and outputs are ignored.
root=fileparts(mfilename('fullpath'));
assert(usejava('jvm'),'Enable the standard MATLAB JVM for checksum verification.');
rows=readlines(fullfile(root,'SHA256SUMS.txt'));
rows=rows(strlength(rows)>0);
bad=strings(0,1);
for i=1:numel(rows)
    row=char(rows(i));
    assert(numel(row)>66 && strcmp(row(65:66),'  '),'Invalid checksum list.');
    name=row(67:end);
    file=fullfile(root,strrep(name,'/',filesep));
    if ~isfile(file) || ~strcmpi(row(1:64),digest(file))
        bad(end+1)=string(name); %#ok<AGROW>
    end
end
if ~isempty(bad)
    fprintf(2,'Missing or changed files\n');fprintf(2,'  %s\n',bad);
    error('BridgePackage:Integrity','%d of %d files differ from the original release.',numel(bad),numel(rows));
end
fprintf('Verified %d distributed files. Use the case input check before running either bridge.\n',numel(rows));
end

function h=digest(file)
id=fopen(file,'rb');assert(id>=0,'Cannot open %s.',file);
guard=onCleanup(@()fclose(id)); %#ok<NASGU>
md=javaMethod('getInstance','java.security.MessageDigest','SHA-256');
while ~feof(id)
    chunk=fread(id,2^20,'*uint8');
    if ~isempty(chunk),md.update(typecast(chunk,'int8'));end
end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
