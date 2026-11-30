function r = aggregate_branches(a,b,mode)
%AGGREGATE_BRANCHES Aggregate legal counts at the actual returned lag only.
if nargin<3, mode='max'; end
assert(ischar(mode) || (isstring(mode) && isscalar(mode)),'loger:Aggregation','Invalid mode.');
assert(any(strcmp(mode,{'min','avgceil','max'})),'loger:Aggregation','Use min, avgceil, or max.');
validateattributes(a,{'numeric'},{'real','finite','integer','nonnegative'});
validateattributes(b,{'numeric'},{'real','finite','integer','nonnegative'});
assert(isequal(size(a),size(b)),'loger:Aggregation','Counts must have identical sizes.');
a=double(a); b=double(b);
switch char(mode)
    case 'min', r=min(a,b);
    case 'avgceil', r=floor((a+b+1)/2);
    case 'max', r=max(a,b);
end
end
