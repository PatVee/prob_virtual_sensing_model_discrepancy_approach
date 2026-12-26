function layouts=kw_select_layouts(stats,B,out)
% KW_SELECT_LAYOUTS  Search the 144-site KW51 grid using training data only.
% Each stats{i} holds A (reference information), G (full-history target
% Gram matrices) and tr (1 or 2). A and G have one m-by-m page per section.
% Return one-based section IDs. Empty and installed layouts come first.
% The search never reads measurements, test scores or archived optima.
chain=double(B.chain(:)); gir=double(B.gir(:)); face=double(B.face(:));
installed=double(B.orig(:).'); ns=numel(chain);
assert(ns==284 && numel(gir)==ns && numel(face)==ns && isscalar(B.span));
assert(all(isfinite(chain)) && all(ismember(gir,[1 2])) && all(ismember(face,[1 2])));
assert(numel(installed)==3 && numel(unique(installed))==3);
[full,coarse]=candidateGrids(chain,gir,face,installed,double(B.span));
bank=prepareBank(stats,ns);
if ~isfolder(out),mkdir(out);end
section=(1:ns)';girder=repmat("A",ns,1);girder(gir==2)="C";
writetable(table(section,girder,chain,face,ismember(section,full),...
    ismember(section,coarse),ismember(section,installed),'VariableNames',...
    {'section','girder','metres_from_Leuven','face','candidate','coarse_candidate','installed'}),...
    fullfile(out,'search_candidates.csv'));

layouts=cell(1,8); layouts{1}=zeros(1,0);layouts{2}=installed;
design=zeros(8,1); design(1)=scoreRows(layouts{1},bank);
keys=["no_gauges";"current_3";"selected_"+string((1:6)')];
trace=table; previous=[];
for k=1:6
    pool=full;if k>3,pool=coarse;end
    fprintf('KW51 search for %d gauges on %d initial sites\n',k,numel(pool));
    [best,J,first,number,total,installedJ,nStart]=oneCount(k,pool,full,previous,installed,bank);
    if k==3,design(2)=installedJ;end
    previous=best;layouts{k+2}=best;design(k+2)=J;
    trace=[trace;table(k,numel(pool),number,first,J,join(string(best)," "),...
        total,nStart,'VariableNames',{'k','exhaustive_candidate_count','enumerated_layouts',...
        'coarse_J','design_J','sections','unique_layouts_scored','distinct_starts'})]; %#ok<AGROW>
    writetable(trace,fullfile(out,'search_trace.csv'));
    fprintf('Selected sections %s. Design RMSE %.7g microstrain.\n',mat2str(best),J);
end
sections=strings(8,1);
for j=2:8,sections(j)=join(string(layouts{j})," ");end
writetable(table(keys,[0;3;(1:6)'],sections,design,'VariableNames',...
    {'layout','count','sections','design_J'}),fullfile(out,'search_layouts.csv'));
fprintf('Scored %d distinct layouts including the empty layout.\n',...
    1+sum(trace.unique_layouts_scored));
end

function [full,coarse]=candidateGrids(x,g,f,installed,span)
% Node 1 is the gauge face except at the Leuven boundary. The adjacent
% element supplies its inward face there. Both faces remain target sections.
full=find(f==1 | abs(x)<=1e-7).';
assert(numel(full)==144 && size(unique([g(full(:)),round(x(full(:)),5)],'rows'),1)==144);
assert(all(ismember(installed,full)),'The installed gauges must be candidate sites.');
anchors=[0 5 16 32 48 66.9325 82.6655 98 109 span];
coarse=installed;
for girder=1:2
    distance=abs(x(full(:))-anchors)+1e5*(g(full(:))~=girder);
    [~,nearest]=min(distance,[],1);
    coarse=[coarse,full(nearest)]; %#ok<AGROW>
end
coarse=unique(coarse,'sorted');
for i=installed
    near=coarse(:)~=i & g(coarse(:))==g(i) & abs(x(coarse(:))-x(i))<=1;
    coarse(near)=[];
end
assert(all(ismember(installed,coarse)) && numel(coarse)>=6);
end

function bank=prepareBank(stats,ns)
assert(iscell(stats) && numel(stats)==8,'Expected four train designs on each track.');
bank=struct([]); counts=zeros(1,2);
for h=1:8
    s=stats{h};m=size(s.A,1);tr=double(s.tr);
    assert(isscalar(tr) && ismember(tr,[1 2]));
    assert(m>0 && isequal(size(s.A),[m m ns]) && isequal(size(s.G),[m m ns]));
    assert(all(isfinite(s.A),'all') && all(isfinite(s.G),'all'));
    counts(tr)=counts(tr)+1;
    % P and its inverse are symmetric. Fold the two off-diagonal weights
    % into one term to halve the work in the target projection.
    upper=find(triu(true(m))); [r,c]=ind2sub([m m],upper);
    off=r~=c; other=sub2ind([m m],c(off),r(off));
    G=reshape(double(s.G),m*m,ns);
    packed=G(upper,:);packed(off,:)=packed(off,:)+G(other,:);
    bank(h).G=packed.';bank(h).A=double(s.A);bank(h).tr=tr;
    bank(h).id=eye(m);bank(h).upper=upper;
end
assert(isequal(counts,[4 4]),'Each track must have four equally weighted designs.');
end

function [best,J,first,number,total,installedJ,nStart]=oneCount(k,pool,full,previous,installed,bank)
% Exhaustive on 144 sites through k=3 and exhaustive on anchors thereafter.
% The cache is local to this k. Every fixed-length base-285 key fits exactly
% in a double because 285^6 is smaller than flintmax.
sets=reshape(nchoosek(pool,k),[],k);number=size(sets,1);
powers=(285.^((k-1):-1:0)).';
cacheKeys=sets*powers;cacheValues=scoreRows(sets,bank);
[first,two]=mink(cacheValues,2);first=first(1);
starts=sets(two,:);installedJ=NaN;
if k==3,installedJ=lookup(sort(installed));end
if k>1
    allowed=setdiff(full,previous);
    adds=sort([repmat(previous,numel(allowed),1),allowed(:)],2);
    [~,j]=min(lookup(adds));starts(end+1,:)=adds(j,:);
end
starts=unique(starts,'rows','stable');nStart=size(starts,1);
terminals=starts;
for i=1:nStart
    current=starts(i,:);currentJ=lookup(current);
    for step=1:35
        allowed=setdiff(full,current);n=numel(allowed);
        swaps=zeros(k*n,k);
        for j=1:k
            other=reshape(current([1:j-1,j+1:k]),1,k-1);
            swaps((j-1)*n+(1:n),:)=[repmat(other,n,1),allowed(:)];
        end
        swaps=sort(swaps,2);
        [v,pos]=min(lookup(swaps));
        if v>=currentJ-1e-9,break,end
        current=swaps(pos,:);currentJ=v;
    end
    terminals(i,:)=current;
end
[J,pos]=min(lookup(terminals));best=terminals(pos,:);total=numel(cacheKeys);
assert(J<=first+1e-9);
    function result=lookup(rows)
        ids=rows*powers;
        [known,loc]=ismember(ids,cacheKeys);
        if any(~known)
            missing=find(~known);
            [newIDs,whichRow,reverse]=unique(ids(missing));
            newScores=scoreRows(rows(missing(whichRow),:),bank);
            loc(missing)=numel(cacheKeys)+reverse;
            cacheKeys=[cacheKeys;newIDs];
            cacheValues=[cacheValues;newScores];
        end
        result=cacheValues(loc);
    end
end

function values=scoreRows(rows,bank)
% For each design, use V=(I+sum A_s)^(-1). Average trace(G_s V) over
% the four designs for each track, then maximise over both tracks and all
% 284 faces. The square root is taken only after the risk aggregation.
n=size(rows,1); k=size(rows,2);values=zeros(n,1);
maxM=max(arrayfun(@(b)size(b.A,1),bank));
batch=max(1,min(512,floor(1e6/(maxM^2))));
ns=size(bank(1).G,1);
hasPageInv=exist('pageinv','builtin')~=0 || exist('pageinv','file')~=0;
for start=1:batch:n
    ix=start:min(start+batch-1,n); count=numel(ix);
    risk=zeros(ns,count,2);
    for h=1:numel(bank)
        b=bank(h);P=b.id;
        for j=1:k,P=P+b.A(:,:,rows(ix,j));end
        if hasPageInv
            V=pageinv(P);
        else
            V=zeros(size(P));
            for p=1:count,V(:,:,p)=P(:,:,p)\b.id;end
        end
        V=reshape(V,[],count);
        risk(:,:,b.tr)=risk(:,:,b.tr)+.25*(b.G*V(b.upper,:));
    end
    values(ix)=sqrt(max(0,max(max(risk,[],3),[],1))).';
    if n>100000 && (mod(start-1,100000)<batch || ix(end)==n)
        fprintf('  Scored %d of %d layouts.\n',ix(end),n);
    end
end
assert(all(isfinite(values)),'A layout has a non-finite score.');
end
