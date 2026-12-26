function A=bw_zip_index(dataRoot,cacheRoot)
%BW_ZIP_INDEX Index campaign files by leaf name, whether loose or in ZIPs.
% This never expands an archive into the data folder. A path from a ZIP
% member is never used as an extraction destination.
A.root=dataRoot; A.cache=cacheRoot;
A.members=struct('archive',{},'member',{},'crc',{},'bytes',{},'name',{});
f=dir(fullfile(dataRoot,'**','*'));
f=f(~[f.isdir]);
for i=1:numel(f)
    file=fullfile(f(i).folder,f(i).name);
    if endsWith(f(i).name,'.zip','IgnoreCase',true)
        z=java.util.zip.ZipFile(file); cl=onCleanup(@()z.close()); en=z.entries();
        while en.hasMoreElements()
            e=en.nextElement();
            if e.isDirectory(), continue; end
            member=char(e.getName()); [~,stem,ext]=fileparts(strrep(member,'\','/'));
            include(file,member,double(e.getCrc()),double(e.getSize()),[stem ext]);
        end
        clear cl
    else
        include('',file,NaN,f(i).bytes,f(i).name);
    end
end
    function include(archive,member,crc,bytes,name)
        if isempty(regexpi(name,['^((LTW|PLSW)_ICETD_[0-9]+_DT_(2022|2025)_.*[.]h5|' ...
                'sensors_bridge_LT_W(21|24)[.]csv|protocol_WTD_(22|25)[.]csv|' ...
                'weights_ICE_TD_(2022|2025)[.]csv)$'],'once'))
            return
        end
        row=struct('archive',archive,'member',member,'crc',crc,'bytes',bytes,'name',name);
        j=find(strcmpi({A.members.name},name),1);
        if isempty(j)
            A.members(end+1)=row;
        else
            dupe=A.members(j);
            if dupe.bytes==bytes && dupe.crc==crc
                return % identical copies in multiple archives
            end
            if endsWith(name,'.csv','IgnoreCase',true) && xor(isempty(dupe.archive),isempty(archive))
                % An explicit CSV overrides a packaged copy. Compare bytes
                % against the ZIP checksum and report any discrepancy.
                if isempty(archive)
                    loose=row; packed=dupe; A.members(j)=row;
                else
                    loose=dupe; packed=row;
                end
                if loose.bytes~=packed.bytes || fileCRC(loose.member)~=packed.crc
                    warning('GB:MetadataOverride','Using %s in place of different %s in %s.',...
                        loose.member,name,packed.archive);
                else
                    fprintf('Using explicit %s (matches archived copy).\n',name);
                end
                return
            end
            assert(false,'GB:Duplicate','Resolve duplicate data for %s before running.',name);
        end
    end
end

function value=fileCRC(path)
fid=fopen(path,'rb');assert(fid>=0,'Cannot open %s.',path);
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
data=fread(fid,Inf,'*uint8');
crc=java.util.zip.CRC32();crc.update(typecast(data,'int8'));
value=double(crc.getValue());
end
