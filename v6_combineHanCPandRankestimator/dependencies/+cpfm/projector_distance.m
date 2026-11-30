function x = projector_distance(a,b)
%PROJECTOR_DISTANCE Spectral norm of aa'-bb' for unit directions; sign invariant.
a=a/norm(a); b=b/norm(b);
% Equivalent to sqrt(1-(a'*b)^2), without cancellation near convergence.
% The dot-product formula rounds angles below sqrt(eps) to zero or noise.
x=min(1,norm(a-b)*norm(a+b)/2);
end
