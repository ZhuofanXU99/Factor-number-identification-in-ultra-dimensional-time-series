function w = weights(lat,dims)
%WEIGHTS Cosine-latitude, equal-pressure normalized weights.
w=cosd(lat(:)); w=w/sum(w); w=reshape(w,[numel(lat) 1 1]); w=repmat(w,[1 dims(2) dims(3)]); w=w/sum(w(:));
end
