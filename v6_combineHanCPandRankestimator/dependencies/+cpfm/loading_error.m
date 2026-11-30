function [loss,permutation,labelled] = loading_error(estimated,truth)
%LOADING_ERROR Minimize the maximum projector error over ONE joint permutation.
% Rank mismatch -> NaN. No component selection, no independent mode matching.
r=size(truth{1},2); labelled=NaN; permutation=[];
if size(estimated{1},2)~=r, loss=NaN; return; end
if r==0, loss=0; labelled=0; return; end
C=zeros(r);
for i=1:r
    for j=1:r
        for k=1:numel(truth)
            C(i,j)=max(C(i,j),cpfm.projector_distance(truth{k}(:,i),estimated{k}(:,j)));
        end
    end
end
labelled=max(diag(C)); values=unique(C(:)); lo=1; hi=numel(values);
while lo<hi
    mid=floor((lo+hi)/2); [ok,~]=match_at(C<=values(mid));
    if ok, hi=mid; else, lo=mid+1; end
end
[~,permutation]=match_at(C<=values(lo)); loss=values(lo);
end
function [ok,p] = match_at(edges)
n=size(edges,1); assigned=zeros(1,n); ok=true;
for i=1:n
    seen=false(1,n);
    [yes,assigned,~]=augment(edges,i,assigned,seen);
    if ~yes, ok=false; p=[]; return; end
end
p=zeros(1,n); for j=1:n, p(assigned(j))=j; end
end
function [yes,assigned,seen]=augment(edges,i,assigned,seen)
% A separate function gives each recursive call its own loop variable j.
% Nested recursion would share j with match_at and overwrite the outer edge.
yes=false;
for j=find(edges(i,:))
    if seen(j), continue; end
    seen(j)=true;
    if assigned(j)==0
        assigned(j)=i; yes=true; return;
    end
    [found,assigned,seen]=augment(edges,assigned(j),assigned,seen);
    if found, assigned(j)=i; yes=true; return; end
end
end
