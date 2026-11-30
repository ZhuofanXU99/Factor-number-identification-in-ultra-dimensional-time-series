function [left,right]=pairs(time,h,H)
% Equal-sized anchor set across all tested h when H is supplied.
if nargin<3,H=h;end
n=numel(time);starts=[1;find(diff(time)~=hours(1))+1];ends=[starts(2:end)-1;n];left=[];
for j=1:numel(starts),assert(ends(j)-starts(j)+1>H);left=[left;(starts(j):ends(j)-H)'];end
right=left+h;assert(all(time(right)-time(left)==hours(h)));
end
