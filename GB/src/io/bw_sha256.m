function h=bw_sha256(file)
% Stream the input to bound peak memory for large campaign HDF5 files.
fid=fopen(file,'rb');assert(fid>=0,'Cannot read %s.',file);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
md=java.security.MessageDigest.getInstance('SHA-256');
while true
    b=fread(fid,1048576,'*uint8');
    if isempty(b),break,end
    md.update(typecast(b,'int8'));
end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
