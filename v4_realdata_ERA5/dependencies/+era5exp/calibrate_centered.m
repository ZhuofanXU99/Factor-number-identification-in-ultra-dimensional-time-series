function out=calibrate_centered(c,nValues,B)
%CALIBRATE_CENTERED Exact centered iid Gaussian calibration via Bartlett-Wishart.
if nargin<2||isempty(nValues),nValues=c.nValues;end
if nargin<3||isempty(B),B=c.nCal;end
assert(B>=20,'era5exp:Calibration','Use B>=20; the production protocol uses B=999.');era5exp.dependency_setup();old=rng;cleanup=onCleanup(@()rng(old)); %#ok<NASGU>
empty=struct('n',{},'T',{},'d',{},'H',{},'M',{},'orderIndex',{},'q',{},'cCal',{},'floor',{},'inflation',{},'status',{});out=struct('version','centered_corrected_v1','seed',c.seed,'B',B,'alpha',c.alpha,'windows',empty);
for si=1:numel(nValues)
 n=nValues(si);T=n-c.H;file=fullfile(c.cacheRoot,sprintf('calibration_centered_n%d.mat',n));M=nan(B,1);if isfile(file),s=load(file);if isfield(s,'M')&&numel(s.M)==B,M=s.M;end,end
 for b=1:B
  if isfinite(M(b)),continue;end
  rng(c.seed+100000*si+b,'twister');Q=loger.wishart_gram(n,c.d);Q=era5exp.center_gram(Q);mx=0;
  for h=1:c.H
   G=era5exp.build_centered_gh(Q,c.d,c.H,h);
   % Use the same checked edge solver as the production Log-ER scan.  The
   % full eig helper is retained only for legacy unit tests; calibration and
   % data runs must record eigensolver fallbacks consistently.
   o=loger.options();o.rbar=c.rbar;o.eigenMethod=c.eigenMethod;
   [up,lo]=loger.edge_eigenvalues(G,o.rbar+1,o);
   mx=max(mx,max(log1p(max([up(:);lo(:)]/2-1,0))));
  end
  M(b)=mx;if mod(b,25)==0||b==B,save(file,'M','-v7.3');fprintf('centered calibration n=%d: %d/%d\n',n,b,B);end
 end
 save(file,'M','-v7.3');k=ceil((B+1)*(1-c.alpha));assert(k<=B,'era5exp:Calibration','B=%d is too small for the specified order statistic.',B);sM=sort(M);q=sM(k);rv=struct('floor',T^(-2/3)/2,'inflation',log(log(T+exp(exp(1)))));rv.cCal=max(q,rv.floor);w=struct('n',n,'T',T,'d',c.d,'H',c.H,'M',M,'orderIndex',k,'q',q,'cCal',rv.cCal,'floor',rv.floor,'inflation',rv.inflation,'status','complete');out.windows(end+1)=w; %#ok<AGROW>
end
era5exp.atomic_save(fullfile(c.cacheRoot,'calibration_centered.mat'),out);
end
