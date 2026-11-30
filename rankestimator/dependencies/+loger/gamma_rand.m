function values = gamma_rand(shape)
% Adapted from the user-supplied fl_gamma_rand.m.
%GAMMA_RAND Independent unit-scale Gamma draws, using base MATLAB only.
%   VALUES = GAMMA_RAND(SHAPE) returns one Gamma(SHAPE(k),1) draw at
%   each entry. SHAPE must be a finite, strictly positive real array.
%   The function consumes the caller's rand/randn stream, controlled by rng.
%
%   For a >= 1, this is the rejection sampler of Marsaglia and Tsang,
%   "A Simple Method for Generating Gamma Variables", ACM TOMS 26 (2000),
%   363--372, doi:10.1145/358407.358414. For a < 1, use the exact identity
%   Gamma(a) = Gamma(a+1) * U^(1/a), with an independent uniform U.
%   No Statistics and Machine Learning Toolbox is needed.

validateattributes(shape, {'numeric'}, {'real','finite','positive'}, ...
    mfilename, 'shape');
shape = double(shape);
if isempty(shape)
    values = zeros(size(shape));
    return;
end
originalShape = shape(:);
boost = originalShape < 1;
workingShape = originalShape + double(boost);
d = workingShape - 1/3;
c = 1 ./ sqrt(9*d);
values = zeros(numel(originalShape), 1);
pending = (1:numel(originalShape)).';
while ~isempty(pending)
    z = randn(numel(pending), 1);
    rootV = 1 + c(pending).*z;
    valid = rootV > 0;
    accepted = false(size(pending));
    if any(valid)
        local = find(valid);
        v = rootV(local).^3;
        zv = z(local);
        u = rand(numel(local), 1);
        % Evaluate logs only where v is strictly positive.
        acceptValid = (u < 1 - 0.0331*zv.^4) | ...
            (log(u) < 0.5*zv.^2 + d(pending(local)).*(1-v+log(v)));
        accepted(local(acceptValid)) = true;
        values(pending(local(acceptValid))) = ...
            d(pending(local(acceptValid))).*v(acceptValid);
    end
    pending = pending(~accepted);
end
if any(boost)
    values(boost) = values(boost).*rand(sum(boost),1).^(1./originalShape(boost));
end
values = reshape(values, size(shape));
end
