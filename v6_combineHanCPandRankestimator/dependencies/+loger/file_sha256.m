function h = file_sha256(path)
%FILE_SHA256 Hash file bytes; no shell or path interpolation.
fid=fopen(path,'rb'); assert(fid>=0,'loger:Hash','Cannot read %s',path);
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid), md.update(fread(fid,1048576,'*uint8')); end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
