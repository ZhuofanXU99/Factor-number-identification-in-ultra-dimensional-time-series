function D = make_dataset(c,job)
%MAKE_DATASET Exact iid Gaussian ambient data, stored once in binary row blocks.
% The SAME observed sample supplies its Gram, Log-ER and all CP fits.
folder=fullfile(c.outputDir,'data',job.id);
key=struct('version',c.version,'dims',c.dimsUHD,'T',c.TLogER,'H',c.H, ...
    'a',c.a,'phi',c.phi,'sigma2',c.sigma2,'seed',job.seed,'blockRows',c.blockRows);
meta=fullfile(folder,'dataset.mat');
if exist(meta,'file')
    s=load(meta,'bundle'); D=s.bundle;
    assert(isequaln(D.key,key),'logercp:DataSignature','Dataset settings changed.');
    D.folder=folder;
    for b=1:numel(D.starts)
        p=dir(fullfile(folder,sprintf('block_%05d.bin',b)));
        assert(~isempty(p) && p.bytes==8*D.counts(b)*D.n,'logercp:Data','Incomplete stored dataset.');
    end
    return;
end
if ~exist(folder,'dir'), mkdir(folder); end
old=rng; restore=onCleanup(@()rng(old)); %#ok<NASGU>
rng(job.seed,'twister');
dims=c.dimsUHD; d=prod(dims); n=c.TLogER+c.H; r=numel(c.a);
[A,~]=cpfm.generate_loadings(dims,r,0);
F=loger.factors(n,c.phi);
w=sqrt(sqrt(2)*c.sigma2*c.a(:))*(d/c.TLogER)^.25;
scores=bsxfun(@times,w,F);
D=struct('storage','files','dims',dims,'d',d,'n',n,'folder',folder, ...
    'starts',1:c.blockRows:d,'counts',[],'Q',zeros(n),'key',key,'truth',[]);
D.counts=min(c.blockRows,d-D.starts+1); D.hashes=cell(size(D.starts));
working=8*(4*min(c.blockRows,d)*n+5*n*n+min(c.blockRows,d)*r)/1024^2;
assert(working<c.memoryMiB,'logercp:Memory','Lower blockRows or increase memoryMiB.');
for b=1:numel(D.starts)
    idx=D.starts(b)+(0:D.counts(b)-1);
    U=logercp.basis_rows(A,idx,dims);
    Y=U*scores+sqrt(c.sigma2)*randn(D.counts(b),n);
    D.Q=D.Q+Y.'*Y; D.hashes{b}=logercp.block_digest(Y);
    target=fullfile(folder,sprintf('block_%05d.bin',b)); tmp=[target,'.tmp'];
    fid=fopen(tmp,'w','ieee-le'); assert(fid>=0,'logercp:Disk','Cannot create data block.');
    try
        written=fwrite(fid,Y,'double'); [message,errnum]=ferror(fid);
        fclose(fid); fid=-1;
        assert(written==numel(Y) && errnum==0,'logercp:Disk','Data write failed: %s',message);
        [ok,msg]=movefile(tmp,target,'f'); assert(ok,'logercp:Disk','%s',msg);
    catch ME
        if fid>=0, fclose(fid); end
        rethrow(ME);
    end
end
D.Q=(D.Q+D.Q.')/2;
D.truth=struct('A',{A},'scores',scores,'weights',w,'factorVariance',ones(r,1), ...
    'phi',c.phi(:),'r',r);
logercp.save_atomic(meta,D);
end
