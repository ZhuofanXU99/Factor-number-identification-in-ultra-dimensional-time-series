function x=fallback_persistence(D,c)
%FALLBACK_PERSISTENCE Explicit fallback when a representation fails.
x=reshape(D.Y(:,end),c.dims)+D.mu;
end
