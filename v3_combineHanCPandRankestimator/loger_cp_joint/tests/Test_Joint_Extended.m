function report = Test_Joint_Extended(deps)
%TEST_JOINT_EXTENDED Independent native equivalence, corruption and resume audit.
root=tempname; mkdir(root); cleanup=onCleanup(@()rmdir(root,'s')); %#ok<NASGU>
rng(1907); checks=0; maxProject=0; maxStep=0; maxScores=0; maxCPCA=0;
for dims={[5 6],[4 5 6]}
 for h=[1 2]
    ds=dims{1}; n=28; d=prod(ds); r=2;
    Y=randn(d,n); P=cpfm.prepare(reshape(Y,[ds n]));
    D=struct('storage','files','folder',fullfile(root,sprintf('K%d_h%d',numel(ds),h)), ...
        'dims',ds,'d',d,'n',n,'Q',Y.'*Y,'starts',1:13:d,'counts',[],'hashes',{{}});
    mkdir(D.folder); D.counts=min(13,d-D.starts+1);
    for b=1:numel(D.starts)
        idx=D.starts(b)+(0:D.counts(b)-1); v=Y(idx,:);
        f=fopen(fullfile(D.folder,sprintf('block_%05d.bin',b)),'w','ieee-le'); fwrite(f,v,'double'); fclose(f);
        D.hashes{b}=logercp.block_digest(v);
    end
    DC=logercp.cache_dataset(D,'cached',1024);
    [A,~]=cpfm.generate_loadings(ds,r,.2); B=cellfun(@(x)cpfm.dual(x,.1),A,'UniformOutput',false);
    for k=1:numel(ds)
        z=logercp.stream_project(D,B,k); zc=logercp.stream_project(DC,B,k);
        for i=1:r
            ref=cpfm.project_mode(P,B,i,k);
            maxProject=max([maxProject,norm(z((i-1)*ds(k)+(1:ds(k)),:)-ref,'fro'), ...
                norm(zc((i-1)*ds(k)+(1:ds(k)),:)-ref,'fro')]);
        end
    end
    o=cpfm.options(struct('h',h,'maxIter',5,'recoverSignal',false,'backend','dense'));
    ca=cpfm.cpca(P,r,o); cb=logercp.stream_cpca(D,r,o,1024);
    maxCPCA=max(maxCPCA,cpfm.loading_error(ca.A,cb.A));
    assert(max(abs(ca.eigenvalues-cb.eigenvalues))<1e-9);
    [hf,tf]=logercp.stream_hope(D,ca.A,o); [hc,tc]=logercp.stream_hope(DC,ca.A,o);
    hd=cpfm.hope(P,ca,o);
    % Independent mode updates using only original dependency primitives.
    A=ca.A; for k=1:numel(ds), A{k}=A{k}./sqrt(sum(A{k}.^2,1)); B{k}=cpfm.dual(A{k},o.gramFloor); end
    for it=1:hf.iterations
        old=A;
        for k=1:numel(ds)
            for i=1:r
                z=cpfm.project_mode(P,B,i,k);
                v=cpfm.leading_eigen(cpfm.sym_lag(z,h),1,o);
                if v.'*old{k}(:,i)<0, v=-v; end
                A{k}(:,i)=v;
            end
            B{k}=cpfm.dual(A{k},o.gramFloor);
            for kk=1:numel(ds)
                maxStep=max([maxStep,norm(A{kk}-tf{it,k}{kk},'fro'),norm(A{kk}-tc{it,k}{kk},'fro')]);
            end
        end
    end
    maxScores=max([maxScores,norm(hd.scores-hf.scores,'fro'),norm(hd.scores-hc.scores,'fro')]);
    assert(hd.iterations==hf.iterations && hd.iterations==hc.iterations);
    assert(hd.nFloored==hf.nFloored && hd.nFloored==hc.nFloored);
    zA=cellfun(@(x)x(:,[]),A,'UniformOutput',false); hz=logercp.stream_hope(DC,zA,o);
    assert(hz.converged && hz.iterations==0 && isequal(size(hz.scores),[0 n]));
    % Same-size corruption must fail, as must truncation.
    f=fopen(fullfile(D.folder,'block_00001.bin'),'r+','ieee-le'); fwrite(f,123,'double'); fclose(f);
    must_fail(@()logercp.read_block(D,1),'logercp:DataIntegrity');
    f=fopen(fullfile(D.folder,'block_00001.bin'),'w'); fwrite(f,0,'double'); fclose(f);
    must_fail(@()logercp.read_block(D,1),'logercp:Data');
    must_fail(@()logercp.cache_dataset(D,'cached',.001),'logercp:Memory');
    checks=checks+1;
 end
end
assert(maxProject<1e-10 && maxStep<1e-8 && maxScores<1e-7 && maxCPCA<1e-7);
c=logercp.config('smoke',deps); c.outputDir=fullfile(root,'partial'); c.families={'uhd'};
c.nRepUHD=2; c.dimsUHD=[4 5 6]; c.TLogER=16; c.H=3; c.rankGrid=1:3;
c.rankOptions.rbar=3; c.nCal=19; c.blockRows=31; c.makePlots=false; c.verbose=false;
c.uhdOptions.maxIter=10; c.contractionBackend='cached';
one=Run_Joint(c,1); assert(strcmp(one.status,'PARTIAL')); resumed=Run_Joint(c); logercp.audit(resumed);
fresh=c; fresh.outputDir=fullfile(root,'clean'); clean=Run_Joint(fresh);
ignore={'fitSeconds'};
assert(isequaln(rmfield(resumed.rows,ignore),rmfield(clean.rows,ignore)));
assert(isequaln(resumed.rankRecords,clean.rankRecords));
% Metadata conflicts, including environment identity, cannot resume.
bad=c; bad.version='bad'; must_fail(@()Run_Joint(bad),'logercp:Signature');
p=fullfile(c.outputDir,'configuration.mat'); s=load(p,'bundle'); saved=s.bundle;
s.bundle.matlabVersion='wrong'; logercp.save_atomic(p,s.bundle);
must_fail(@()Run_Joint(c),'logercp:Environment');
saved.signature.sources{1,2}=[saved.signature.sources{1,2},'% changed']; logercp.save_atomic(p,saved);
must_fail(@()Run_Joint(c),'logercp:Signature'); checks=checks+1;
% A partial data generation (metadata absent) is deterministically regenerated.
c.outputDir=fullfile(root,'regen'); jobs=logercp.jobs(c); d1=logercp.make_dataset(c,jobs(1));
delete(fullfile(d1.folder,'dataset.mat')); delete(fullfile(d1.folder,'block_00002.bin'));
d2=logercp.make_dataset(c,jobs(1)); assert(isequaln(d1.Q,d2.Q) && isequal(d1.hashes,d2.hashes));
sp=loger.spectra_gram(d2.Q,d2.d,c.TLogER,c.H,c.rankOptions);
Y=zeros(d2.d,d2.n); for b=1:numel(d2.starts), ix=d2.starts(b)+(0:d2.counts(b)-1); Y(ix,:)=logercp.read_block(d2,b); end
[a,pa]=loger.estimate(Y,c.TLogER,c.H,.1,c.rankOptions); [b,pb]=loger.scan_spectra(sp,.1,c.rankOptions);
assert(a.rs==b.rs && a.stopLag==b.stopLag && strcmp(a.status,b.status));
assert(isequal([pa.rPlus],[pb.rPlus]) && isequal([pa.rMinus],[pb.rMinus])); checks=checks+1;
% Work-unit merger preserves job identities, calibration and all statistics.
main=c; main.outputDir=fullfile(root,'merge');
for u=1:2
    part=main; part.outputDir=fullfile(main.outputDir,'work_units',sprintf('unit_%03d',u)); Run_Joint(part,u);
end
merged=Merge_Joint_WorkUnits(main); logercp.audit(merged);
assert(isequaln(rmfield(merged.rows,ignore),rmfield(clean.rows,ignore)));
again=Merge_Joint_WorkUnits(main); assert(isequaln(again.rows,merged.rows)); checks=checks+1;
report=struct('passed',true,'groups',checks,'maxProject',maxProject,'maxModeUpdate',maxStep, ...
    'maxScores',maxScores,'maxCPCA',maxCPCA,'matlabVersion',version,'date',datestr(now,30));
fprintf('PASS: %d extended groups; max mode error %.3g, score error %.3g.\n',checks,maxStep,maxScores);
end
function must_fail(f,id)
caught=false; try, f(); catch ME, caught=strcmp(ME.identifier,id); if ~caught, rethrow(ME); end; end
assert(caught,'Expected error %s.',id);
end
