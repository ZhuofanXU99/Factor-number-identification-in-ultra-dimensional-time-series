function Run_V6_Worker(kind,worker,nworkers)
% Shard index is computational only; each draw has a fixed global seed.
if nargin<2,worker=1;end;if nargin<3,nworkers=1;end
c=erv6.config; maxNumCompThreads(1);
folder=fullfile(c.out,kind);if ~exist(folder,'dir'),mkdir(folder);end
switch kind
 case 'goe', total=400;
 case 'main', total=1200;
 case 'null', total=4*c.nNull;
 case 'cp', total=100;
 case 'actual_extra',total=4*ceil((c.Bextended-c.B)/10);
 otherwise,error('Unknown work kind');
end
for j=worker:nworkers:total
 file=fullfile(folder,sprintf('job_%05d.mat',j));if exist(file,'file'),continue;end
 started=tic;
 try
  switch kind
   case 'goe'
    s=ceil(j/100);b=mod(j-1,100)+1;count=1000;if b==100,count=999;end
    result=erv6.goe_pool(c.T(s),b,c.goeSeedBase,count);result.size=s;result.batch=b;
   case {'main','null'}
    if strcmp(kind,'main')
     s=ceil(j/300);rep=mod(j-1,100)+1;
     % floor, rather than ceil, groups exactly 100 reps per case.
     ca=floor(mod(j-1,300)/100)+1;
     seed=c.dataSeedBase+100000000+(s-1)*1000000+ca*10000+rep;
     beta=c.beta(ca,:);phi=c.phi(ca,:);
    else
     s=ceil(j/c.nNull);ca=0;rep=mod(j-1,c.nNull)+1;
     seed=c.nullSeedBase+s*1000000+rep;beta=[];phi=[];
    end
    rng(seed,'twister');Q=loger.simulate_gram(c.dims(s,:),c.T(s),c.H,beta,phi,1);
    sp=erv6.spectra(Q,prod(c.dims(s,:)),c.T(s),c.H);
    result=struct('sp',sp,'size',s,'caseId',ca,'rep',rep,'seed',seed);
    if strcmp(kind,'main')
     old=load(fullfile(c.original,sprintf('data_c%d_s%d.mat',ca,s)),'bundle');
     oldp=old.bundle.paths{rep};oldp=oldp(strcmp({oldp.variant},'cal')).path;
     oldr=old.bundle.records{rep};oldr=oldr(strcmp({oldr.variant},'cal'));
     [a,p]=loger.scan_spectra(sp,oldr.cT,loger.options());
     assert(isequal([p.rPlus],[oldp.rPlus]) && isequal([p.rMinus],[oldp.rMinus]),'Legacy branches mismatch');
     assert(a.stopLag==oldr.stopLag && strcmp(a.status,oldr.status),'Legacy stop mismatch');
     assert(abs(sp.sigma2hat-oldr.sigma2hat)<1e-12,'Legacy variance mismatch');
     result.baselineMatched=true;
    end
   case 'actual_extra'
    nb=ceil((c.Bextended-c.B)/10);s=ceil(j/nb);b=mod(j-1,nb)+1;
    indices=c.B+(b-1)*10+(1:10);indices=indices(indices<=c.Bextended);
    M=zeros(size(indices));residual=M;fallback=M;
    for ii=1:numel(indices)
     seed=c.calSeedBase+s*1000000+indices(ii);rng(seed,'twister');
     Q=loger.simulate_gram(c.dims(s,:),c.T(s),c.H,[],[],1);
     sp=erv6.spectra(Q,prod(c.dims(s,:)),c.T(s),c.H,1);
     M(ii)=max(log1p(max([sp.upper(:);sp.lower(:)]/2-1,0)));
     ei=[sp.eigenInfo{:}];residual(ii)=max([ei.maxResidual]);fallback(ii)=sp.fallbackCount;
    end
    result=struct('size',s,'indices',indices,'M',M,'residual',residual,'fallback',fallback);
   case 'cp'
    result=erv6.cp_spectra(j,c);
  end
  result.seconds=toc(started);result.numericalStatus='ok';result.codeVersion=c.version;
  erv6.atomic(file,result);
 catch err
  failure=struct('job',j,'kind',kind,'message',getReport(err,'extended','hyperlinks','off'));
  save([file '.failure.mat'],'failure');rethrow(err);
 end
 if mod(j-worker,10*nworkers)==0 || j+nworkers>total
  fprintf('%s worker %d: job %d/%d (%.2fs)\n',kind,worker,j,total,result.seconds);
 end
end
end
