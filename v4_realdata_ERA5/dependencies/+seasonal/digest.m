function out=digest(x)
if ischar(x)||isstring(x),bytes=uint8(char(x));else,bytes=typecast(x(:),'uint8');end
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);out=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
