function rv = ridge_values(q,T)
%RIDGE_VALUES Positive log-scale floor and slowly diverging inflation.
validateattributes(q,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(T,{'numeric'},{'scalar','integer','>=',2,'finite'});
rv.floor=T^(-2/3)/2;
rv.inflation=log(log(T+exp(exp(1))));
rv.cCal=max(q,rv.floor); rv.cInfl=rv.inflation*rv.cCal;
end
