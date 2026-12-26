function S = kw_read_tracking(input,expected)
%KW_READ_TRACKING Convert the public KW51 hourly monitoring data to 916 pairs.
% Work in a fresh temporary directory. Never modify the data supplied.
stage = tempname;
mkdir(stage);
clean = onCleanup(@()rmdir(stage,'s')); %#ok<NASGU>
if endsWith(input,'.zip','IgnoreCase',true)
    local = fullfile(stage,'trackedmodes.mat');
    z = javaObject('java.util.zip.ZipFile',input);
    closeZip = onCleanup(@()z.close());
    items = z.entries();
    while items.hasMoreElements()
        e = items.nextElement();
        if ~isempty(regexp(char(e.getName()),'(?:^|[/\\])trackedmodes\.mat$','once'))
            kw51bearingio.copy_member(z,e,local);
            break
        end
    end
    clear closeZip
    assert(isfile(local),'KW51:Tracking','No trackedmodes.mat in %s.',input);
else
    local = input;
end
raw = load(local);
% Keep the paired frequency and damping rows from the same hour. Some
% copies of the MATLAB data nest the matrices within an outer structure.
[clocks,arrays] = numeric_fields(raw);
first = datenum(2019,10,1);
hours = first + (0:1463)'/24;
ids = cellstr(datestr(hours,'yyyymmdd_HHMMSS'));
order = [1 2 3 5 4 6];
for i=1:numel(arrays)
    a = arrays{i};
    n = size(a,1);
    windows = {};
    for t=1:numel(clocks)
        d = clocks{t};
        if numel(d)~=n, continue; end
        [valid,idx] = ismember(round(hours*24),round(d(:)*24));
        if all(valid), windows{end+1}=idx; end %#ok<AGROW>
    end
    % The published 11,328-hour array begins at 01 October 2018 00:00.
    % If the time vector is external, accept only an exact data match.
    if n==11328, windows{end+1}=(365*24+(1:1464))'; end %#ok<AGROW>
    if n==1464, windows{end+1}=(1:1464)'; end %#ok<AGROW>
    for w=1:numel(windows)
        idx = windows{w};
        f = a(idx,order);
        for j=1:numel(arrays)
            if j==i || size(arrays{j},1)~=n, continue; end
            xi = arrays{j}(idx,order)/100;  % tracked damping is in percent
            keep = all(isfinite(f) & f>0 & isfinite(xi) & xi>0 & xi<0.1,2);
            if nnz(keep)~=916, continue; end
            digest = kw_modal_fingerprint(ids(keep),f(keep,:),xi(keep,:));
            if ~strcmpi(digest,expected), continue; end
            S.sample_ids = ids(keep);
            S.sample_sdn = hours(keep);
            S.fe_modes = (1:6)';
            S.frequency_Hz = f(keep,:);
            S.damping_ratio = xi(keep,:);
            S.frequency_ratio = S.frequency_Hz./median(S.frequency_Hz,1);
            S.median_damping = median(S.damping_ratio,1);
            S.source_sha256 = kw916_sha256(local);
            S.policy = 'Complete Oct-Nov 2019 records with first six tracked modes mapped to FE order.';
            return
        end
    end
end
error('KW51:Tracking', ...
    ['The modal file did not reproduce the 916 measured records. Check the original ' ...
    'trackedmodes.zip release or provide modal_samples.csv per data/README.md.']);
end

function [times,arrays] = numeric_fields(v)
% The release uses a time dimension and a mode dimension. Confirm the
% contents numerically so that other environmental channels cannot enter.
times={}; arrays={};
if isstruct(v) && isscalar(v)
    names=fieldnames(v);
    for j=1:numel(names)
        [t,a]=numeric_fields(v.(names{j}));
        times=[times,t]; arrays=[arrays,a]; %#ok<AGROW>
    end
elseif isdatetime(v) && isvector(v)
    times={datenum(v(:))};
elseif isnumeric(v) && isreal(v) && ismatrix(v)
    if isvector(v) && numel(v)>=1464
        times={double(v(:))};
    elseif min(size(v))>=6 && max(size(v))>=1464
        if size(v,1)<size(v,2), v=v.'; end
        arrays={double(v(:,1:6))};
    end
end
end
