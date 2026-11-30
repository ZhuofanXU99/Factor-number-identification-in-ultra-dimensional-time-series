function S=sym_lag(Y,h,time)
[a,b]=eastasia.pairs(time,h);S=Y(:,b)*Y(:,a)'/numel(a);S=(S+S')/2;
end
