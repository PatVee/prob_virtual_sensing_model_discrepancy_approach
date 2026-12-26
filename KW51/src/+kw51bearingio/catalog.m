function [catalog,info]=catalog(folder,stage,wanted,month)
% Index central directories. Empty wanted means audit every available passage.
files=dir(fullfile(folder,'traindata*.zip')); names={files.name};
keep=~cellfun('isempty',regexp(names,'^traindata_\d{6}(_part\d+)?(\s*\(\d+\))?\.zip$','once'));
names=sort(names(keep));
if nargin>3, names=names(cellfun(@(s)strcmp(s(11:16),month),names)); end
selectAll=isempty(wanted);
if ~selectAll
    months=unique(cellfun(@(s)s(11:16),wanted,'UniformOutput',false));
    use=cellfun(@(s)any(strcmp(s(11:16),months)),names);names=names(use);
end
assert(~isempty(names),'KW51:RawArchives','No matching original train ZIP files in %s.',folder);
index=containers.Map('KeyType','char','ValueType','double');
catalog=struct('event_id',{},'path',{},'source_member',{},'raw_archive',{},'bytes',{},'crc32',{});
clock=tic;total=0;duplicate=0;
for k=1:numel(names)
    zip=javaObject('java.util.zip.ZipFile',fullfile(folder,names{k}));guard=onCleanup(@()zip.close());
    items=zip.entries();
    while items.hasMoreElements()
        entry=items.nextElement();member=char(entry.getName());
        tok=regexp(member,'(?:^|[/\\])(traindata_\d{8}_\d{6})\.mat$','tokens','once');
        if isempty(tok)||entry.isDirectory(),continue;end
        id=tok{1};total=total+1;bytes=double(entry.getSize());crc=double(entry.getCrc());
        if isKey(index,id)
            previous=catalog(index(id));
            assert(bytes==previous.bytes && crc==previous.crc32,'KW51:ZipConflict', ...
                'Conflicting copies of %s in %s and %s.',id,previous.raw_archive,names{k});
            duplicate=duplicate+1;continue
        end
        catalog(end+1)=struct('event_id',id,'path',fullfile(stage,[id '.mat']), ...
            'source_member',member,'raw_archive',names{k},'bytes',bytes,'crc32',crc); %#ok<AGROW>
        index(id)=numel(catalog);
    end
    clear guard
end
uniqueCount=numel(catalog);
if ~selectAll
    missing=wanted(~ismember(wanted,{catalog.event_id}));
    assert(isempty(missing),'KW51:RawMissing','Requested passage(s) absent from %s: %s',folder,strjoin(missing,', '));
    catalog=catalog(ismember({catalog.event_id},wanted));
end
assert(~isempty(catalog),'KW51:RawMissing','No matching passage MAT members were found.');
[~,order]=sort({catalog.event_id});catalog=catalog(order);
indexSeconds=toc(clock);clock=tic;
for k=1:numel(names)
    ix=find(strcmp({catalog.raw_archive},names{k}));if isempty(ix),continue;end
    zip=javaObject('java.util.zip.ZipFile',fullfile(folder,names{k}));guard=onCleanup(@()zip.close());
    for j=ix(:)'
        entry=zip.getEntry(catalog(j).source_member);kw51bearingio.copy_member(zip,entry,catalog(j).path);
    end
    clear guard
end
info=struct('archives',{names},'entries',total,'unique',uniqueCount,'duplicates',duplicate, ...
    'extracted',numel(catalog),'bytes',sum([catalog.bytes]),'indexSeconds',indexSeconds,'extractSeconds',toc(clock));
fprintf('ZIP input: %d unique passages indexed, %d extracted (%.2f s indexing, %.2f s extraction).\n', ...
    info.unique,info.extracted,info.indexSeconds,info.extractSeconds);
end
