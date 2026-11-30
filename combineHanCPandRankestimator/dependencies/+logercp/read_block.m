function Y = read_block(D,b)
%READ_BLOCK Read one exact double block. No new noise is drawn during fitting.
first=D.starts(b); last=first+D.counts(b)-1;
if strcmp(D.storage,'memory'), Y=D.Y(first:last,:); return; end
path=fullfile(D.folder,sprintf('block_%05d.bin',b));
f=dir(path); assert(~isempty(f) && f.bytes==8*D.counts(b)*D.n,'logercp:Data','Incomplete block.');
fid=fopen(path,'r','ieee-le'); assert(fid>=0,'logercp:Data','Cannot open %s',path);
clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
[Y,count]=fread(fid,[D.counts(b),D.n],'double=>double');
assert(count==D.counts(b)*D.n,'logercp:Data','Short read.');
if isfield(D,'hashes')
    assert(strcmp(logercp.block_digest(Y),D.hashes{b}),'logercp:DataIntegrity','Corrupted data block: %s',path);
end
end

