function opts = options()
%OPTIONS Defaults for the bilateral Log-ER estimator; no data demeaning.
opts = struct('rbar',8,'pairTol',0.10,'eigenMethod','auto', ...
    'denseCutoff',192,'eigTol',1e-10,'eigMaxIter',2000,'rank_aggregation','max');
end
