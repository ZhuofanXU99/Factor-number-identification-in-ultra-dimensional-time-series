function proxy_driver(root,work,Y,Q,dims,seed)
% Size 2. Keep Y in MATLAB and exchange projections with the R estimator.
n=size(Y,2); coords=prod(dims);
writebin(fullfile(work,'gram.bin'),Q);
call_backend(root,work,'proxy',[dims n seed]);
request=fullfile(work,'request'); exitPath=fullfile(work,'exit.txt');
counter=0; pcCov=[]; pcBasis=[]; started=tic;
try
    while ~isfile(exitPath)
        if ~isfile(request)
            assert(toc(started)<24*3600,'No reply from R for 24 hours.')
            pause(.012); continue
        end
        values=strsplit(strtrim(fileread(request)));
        type=values{1}; num=str2double(values{2});
        j=str2double(values{3}); r=str2double(values{4});
        assert(num==counter+1)
        a=readbin(fullfile(work,'args.bin'));
        out=fullfile(work,'out.bin');
        switch type
            case 'BASIS'
                pcBasis=reshape(a,n,r);
                W=zeros(n,10*r);
                for h=1:r
                    basis=pcBasis(:,h)-mean(pcBasis(:,h));
                    for lag=1:10
                        W(lag+1:end,(h-1)*10+lag)=basis(1:end-lag)/(n-lag);
                    end
                end
                W=W-mean(W,1);
                pcCov=Y*W;
            case 'LAGS'
                xc=a-mean(a); coef=pcBasis'*xc;
                assert(norm(xc-pcBasis*coef)<1e-9*norm(xc))
                projected=reshape(reshape(pcCov,coords*10,[])*coef,coords,10);
                writebin(out,projected);
            case 'DPI'
                other=setdiff(1:3,j,'stable');
                B=reshape(a,prod(dims(other)),r);
                V=zeros(n,dims(j),r);
                for t=1:n
                    X=reshape(permute(reshape(Y(:,t),dims),[j other]),dims(j),[]);
                    V(t,:,:)=reshape(X*B,[1 dims(j) r]);
                end
                writebin(out,V);
            otherwise
                error('Unknown contraction %s',type)
        end
        delete(request); counter=num;
        tmp=fullfile(work,'response.tmp');
        fid=fopen(tmp,'w'); assert(fid>=0)
        fprintf(fid,'%d\n',num); fclose(fid);
        movefile(tmp,fullfile(work,'response'));
        started=tic;
    end
catch err
    fid=fopen(fullfile(work,'server_error'),'w');
    if fid>=0, fprintf(fid,'%s\n',err.message); fclose(fid); end
    rethrow(err)
end
if str2double(strtrim(fileread(exitPath)))~=0
    error('comparison:backend','%s',fileread(fullfile(work,'backend.log')))
end
end

function writebin(path,value)
f=fopen(path,'w','ieee-le'); assert(f>=0)
clean=onCleanup(@() fclose(f));
assert(fwrite(f,value,'double')==numel(value))
end

function value=readbin(path)
f=fopen(path,'r','ieee-le'); assert(f>=0)
clean=onCleanup(@() fclose(f));
value=fread(f,Inf,'*double');
end
