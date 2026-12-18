function xi=calibrate_comparison(T)
%CALIBRATE_COMPARISON Build only the requested GOE cutoffs from scratch.
if nargin==0, T=[160 320 376 776]; end
assert(isvector(T) && all(ismember(T,[160 320 376 776])))
root=setup_comparison();
folder=fullfile(root,'calibration');
M=99999; alpha=.005; order=ceil(M*alpha); batchSize=1000;
xi=zeros(size(T));
for j=1:numel(T)
    t=T(j);
    if t<=320, seedBase=860000000; else, seedBase=710000000; end
    dst=fullfile(folder,sprintf('goe_T%d_seed%d_M%d_k%d.mat',t,seedBase,M,order));
    if ~isfile(dst)
        if exist('goe_top2_mex','file')~=3
            erRoot=fileparts(which('er_estimator'));
            mex('-R2018a',fullfile(erRoot,'goe_top2_mex.c'),'-lmwlapack','-outdir',erRoot);
        end
        fprintf('Calibrating T=%d with %d GOE draws\n',t,M)
        eta=zeros(M,1);
        for k=1:ceil(M/batchSize)
            idx=(k-1)*batchSize+1:min(k*batchSize,M);
            draw=erv6.goe_pool(t,k,seedBase,numel(idx));
            assert(draw.seed==seedBase+1000*t+k && all(isfinite(draw.eta)))
            eta(idx)=draw.eta;
        end
        sorted=sort(eta); cutoff=sorted(order);
        assert(nnz(eta<cutoff)==order-1 && nnz(eta<=cutoff)==order)
        tmp=[tempname(folder) '.mat'];
        save(tmp,'cutoff','t','seedBase','M','order');
        movefile(tmp,dst,'f');
    end
    data=load(dst);
    assert(isequal([data.t data.seedBase data.M data.order],[t seedBase M order]))
    xi(j)=data.cutoff;
    assert(isfinite(xi(j)) && xi(j)>0 && xi(j)<1)
end
end
