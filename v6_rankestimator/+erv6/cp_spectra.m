function result=cp_spectra(rep,c)
old=load(fullfile(c.cpOriginal,'jobs',sprintf('uhd_s2_rep%04d.mat',rep)),'bundle');old=old.bundle;
% These two complete Grams were independently regenerated in the v3 audit.
prior=fullfile(fileparts(c.root),'v3_combineHanCPandRankestimator','loger_cp_joint','validation', ...
 sprintf('refit_rep%04d_max_v3',rep),'regenerated_gram_truth_max_v3.mat');
seed=c.cpSeedBase+rep; rng(seed,'twister'); d=prod(c.dims(2,:));n=c.T(2)+c.H;
if exist(prior,'file')
 p=load(prior,'Q','truth');Q=p.Q;truth=p.truth;source='verified_v3_actual_gram';
else
 [A,~]=cpfm.generate_loadings(c.dims(2,:),3,0);
 F=loger.factors(n,[.65 .55 .45]);w=c.beta(1,:)'*(d/c.T(2))^.25;
 scores=w.*F;Q=zeros(n);
 for first=1:32768:d
  idx=first:min(first+32767,d);U=logercp.basis_rows(A,idx,c.dims(2,:));
  Y=U*scores+randn(numel(idx),n);Q=Q+Y.'*Y;
 end
 Q=(Q+Q.')/2;truth=struct('A',{A},'scores',scores,'weights',w,'factorVariance',ones(3,1),'phi',[.65;.55;.45],'r',3);
 source='actual_ambient_blocks_regenerated';
end
sp=erv6.spectra(Q,d,c.T(2),c.H); rr=old.rankRecords(strcmp({old.rankRecords.variant},'cal'));
[ao,ap]=loger.scan_spectra(sp,rr.cT,loger.options());op=old.rankPaths{1};
assert(isequal([ap.rPlus],[op.rPlus]) && isequal([ap.rMinus],[op.rMinus]),'CP old branches mismatch');
assert(ao.stopLag==rr.stopLag && strcmp(ao.status,rr.status),'CP old stop mismatch');
assert(abs(sp.sigma2hat-rr.sigma2hat)<1e-12,'CP variance mismatch');
G=logercp.cp_gram(truth.A,truth.A);zeroHS=sqrt(mean(sum(truth.scores.*(G*truth.scores),1)));
result=struct('sp',sp,'Q',Q,'size',2,'caseId',4,'rep',rep,'seed',seed,'truth',truth,'zeroHS',zeroHS, ...
 'source',source,'fixedFits',old.rows(startsWith({old.rows.policy},'fixed_R')),'baselineMatched',true);
end
