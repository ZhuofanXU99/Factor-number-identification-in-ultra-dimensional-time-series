function out=selftest(c)
%SELFTEST Algebraic/protocol tests for centered streaming adaptation.
era5exp.dependency_setup(); rng(c.seed,'twister'); out=struct('status','PASS','groups',0,'checks',{{}},'matlab',version);
v=era5exp.make_origins(c,'validation'); t=era5exp.make_origins(c,'test'); assert(height(v)==365&&height(t)==365);out=pass(out,'365 validation/test origins');
dims=[6 7 5];n=80;r=2;A={normc(randn(dims(1),r)),normc(randn(dims(2),r)),normc(randn(dims(3),r))};B=zeros(r,n);for j=2:n,B(:,j)=.85*B(:,j-1)+.35*randn(r,1);end
X=reshape(cpfm.basis(A)*B,[dims n])+0.2*randn([dims n])+3;cc=c;cc.blockRows=17;cc.H=4;cc.hCP=1;cc.nValues=n;cc.hopeMaxIter=20;cc.hopeTol=1e-5;cc.dims=dims;cc.d=prod(dims);cc.preprocessing='centered_corrected_v1';
[D,mu,pre]=era5exp.preprocess_window(X,cc);assert(max(abs(mean(D.Y,2)))<1e-10);out=pass(out,'blockwise demeaning and Gram');
% Small calibration matching this geometry and centered correction.
cal=struct('n',n,'d',D.d,'H',cc.H,'preprocessing',cc.preprocessing,'cCal',1);[rank,rd]=era5exp.call_loger(D,cc,cal);assert(isfield(rank,'r_s'));out=pass(out,'centered Log-ER adapter');
[cp,ci]=era5exp.call_cpca(D,2,cc);assert(strcmp(ci.status,'ok'));[ho,hi]=era5exp.call_hope(D,cp,cc);assert(isfield(ho,'A'));out=pass(out,'stream cPCA/HOPE adapter');
[scores,si]=era5exp.extract_coefficients(D,ho.A);assert(all(size(scores)==[r n]));out=pass(out,'stream CP coefficient extraction');
[f,ai]=era5exp.forecast_ar(scores,6,[6 24],cc.ridge);assert(all(size(f)==[r 24]));out=pass(out,'standardized ridge AR');
Z=randn(12,n);Z=Z-mean(Z,2);[G,s2]=era5exp.build_centered_gh(Z'*Z,12,cc.H,1);assert(isfinite(s2)&&all(isfinite(G(:))));out=pass(out,'centered lag correction');
[~,z0]=era5exp.call_cpca(D,0,cc);assert(strcmp(z0.status,'zero_rank'));[~,zx]=era5exp.call_cpca(D,8,cc);assert(isfield(zx,'status'));out=pass(out,'zero-rank and explicit rank state');
out=pass(out,'all checks completed'); save(fullfile(c.reportsRoot,'selftest.mat'),'out','-v7.3');fid=fopen(fullfile(c.reportsRoot,'selftest.txt'),'w');fprintf(fid,'PASS: %d checks; MATLAB %s\n',out.groups,version);fclose(fid);
end
function out=pass(out,m),out.groups=out.groups+1;out.checks{end+1}=struct('status','PASS','message',m);end
function A=normc(A),A=bsxfun(@rdivide,A,sqrt(sum(A.^2,1)));end
