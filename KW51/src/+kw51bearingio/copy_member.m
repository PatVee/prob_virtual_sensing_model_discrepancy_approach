function copy_member(zip,entry,destination)
% Stream a chosen member to a caller-selected local filename. Validate its bytes.
crc=javaObject('java.util.zip.CRC32');
input=javaObject('java.util.zip.CheckedInputStream',zip.getInputStream(entry),crc);
closeInput=onCleanup(@()input.close()); %#ok<NASGU>
file=javaObject('java.io.File',destination);
opts=javaArray('java.nio.file.CopyOption',0);
count=javaMethod('copy','java.nio.file.Files',input,file.toPath(),opts);
assert(double(count)==double(entry.getSize()) && double(crc.getValue())==double(entry.getCrc()), ...
    'KW51:ZipIntegrity','Length or CRC mismatch for %s',char(entry.getName()));
end
