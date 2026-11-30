function h=file_hash(path)
fid=fopen(path,'rb');assert(fid>=0);clean=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true,bytes=fread(fid,1048576,'*uint8');if isempty(bytes),break;end;md.update(bytes);end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
