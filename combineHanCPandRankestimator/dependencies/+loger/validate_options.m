function validate_options(opts,T)
%VALIDATE_OPTIONS Reject invalid rank bounds and numerical options.
if isfield(opts,'rank_aggregation')
    loger.aggregate_branches(0,0,opts.rank_aggregation);
end
validateattributes(T,{'numeric'},{'scalar','real','finite','integer','>=',2});
validateattributes(opts.rbar,{'numeric'},{'scalar','real','finite','integer','>=',1,'<',T});
validateattributes(opts.pairTol,{'numeric'},{'scalar','real','finite','positive'});
validatestring(opts.eigenMethod,{'auto','full','eigs'});
validateattributes(opts.denseCutoff,{'numeric'},{'scalar','integer','>=',2});
validateattributes(opts.eigTol,{'numeric'},{'scalar','real','finite','positive','<',1});
validateattributes(opts.eigMaxIter,{'numeric'},{'scalar','finite','integer','positive'});
end
