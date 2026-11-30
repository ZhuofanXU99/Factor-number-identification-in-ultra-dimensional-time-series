function h = block_digest(Y)
%BLOCK_DIGEST SHA-256 of the in-memory double block, detects same-size damage.
md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(Y(:),'int8'));
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
