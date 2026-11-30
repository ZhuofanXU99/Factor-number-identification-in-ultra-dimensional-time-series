function Run_V6_Collect(includeExtended)
% Replay every selector on the same cached spectra and audited CP fits.
if nargin<1,includeExtended=true;end
c=erv6.config;[pools,calibration]=erv6.calibrations(includeExtended);nt=2+includeExtended;
rr=cell((1200+800+100)*nt*9,1);ridx=0;cr=cell(100*nt*20,1);cidx=0;
lf=fopen(fullfile(c.out,'lag_results.csv'),'w');closer=onCleanup(@()fclose(lf));
fprintf(lf,'family,case,size,rep,seed,tier,method,alpha,lag,rPlus,rMinus,chi,branchStatusPlus,branchStatusMinus,isStop,postStop\n');
audit=struct('branchAlphaViolations',0,'er3VsEr1Violations',0,'mainBaselineMatches',0,'cpBaselineMatches',0,'fallbackCount',0,'maxResidual',0,'nonpositiveEdge',0);
for family={'main','null','cp'}
 family=family{1};if strcmp(family,'main'),n=1200;elseif strcmp(family,'null'),n=800;else,n=100;end
 for j=1:n
  f=fullfile(c.out,family,sprintf('job_%05d.mat',j));assert(exist(f,'file')==2,'Missing %s',f);z=load(f,'result');z=z.result;
  s=z.size;ca=z.caseId;rep=z.rep;sp=z.sp;
  if ca==0,target=0;structural=0;elseif ca==4,target=3;structural=3;else,target=c.target(ca);structural=3;end
  if isfield(z,'baselineMatched')
   if strcmp(family,'main'),audit.mainBaselineMatches=audit.mainBaselineMatches+z.baselineMatched;else,audit.cpBaselineMatches=audit.cpBaselineMatches+z.baselineMatched;end
  end
  audit.fallbackCount=audit.fallbackCount+sp.fallbackCount;ei=[sp.eigenInfo{:}];audit.maxResidual=max(audit.maxResidual,max([ei.maxResidual]));
  audit.nonpositiveEdge=audit.nonpositiveEdge+any([sp.upper(:);sp.lower(:)]<=0);
  for tier=1:nt
   cal=pools{s}.tier(tier);counts=zeros(24,2,3,3); % lag,side,alpha,method
   for mi=1:3
    method=c.methods{mi};
    for ai=1:3
     [o,p]=scan_method(sp,method,ai,cal,8,.1);counts(:,1,ai,mi)=[p.rPlus];counts(:,2,ai,mi)=[p.rMinus];
     capP=strcmp({p.branchStatusPlus},'no_plateau_cap');capM=strcmp({p.branchStatusMinus},'no_plateau_cap');
     row=struct('family',family,'caseId',ca,'size',s,'T',c.T(s),'d',prod(c.dims(s,:)),'rep',rep,'dataSeed',z.seed, ...
      'tier',cal.name,'method',method,'alpha',c.alpha(ai),'structuralRank',structural,'targetRank',target,'rHat',o.rHat, ...
      'correct',double(o.rHat==target),'under',double(o.rHat<target),'over',double(o.rHat>target),'stopLag',o.stopLag,'scanStatus',o.status, ...
      'lowerDet',o.lowerDet,'upperDet',o.upperDet,'noPlateauAny',o.anyNoPlateau,'noPlateauPlus',sum(capP),'noPlateauMinus',sum(capM), ...
      'noPlateauStop',capP(o.stopLag)||capM(o.stopLag),'confirmedAtCapAny',o.anyConfirmedAtCap,'rPlusStop',o.rPlusStop,'rMinusStop',o.rMinusStop, ...
      'anyPositiveBranch',any([p.rPlus]>0|[p.rMinus]>0),'numericalStatus',z.numericalStatus,'spectraFile',f);
     ridx=ridx+1;rr{ridx}=row;
     for h=1:24
      fprintf(lf,'%s,%d,%d,%d,%d,%s,%s,%.6g,%d,%d,%d,%.16g,%s,%s,%d,%d\n',family,ca,s,rep,z.seed,cal.name,method,c.alpha(ai),h, ...
       p(h).rPlus,p(h).rMinus,p(h).chi,p(h).branchStatusPlus,p(h).branchStatusMinus,p(h).isStop,p(h).postStop);
     end
     if strcmp(family,'cp')
      for alg={'cpca','hope'}
       cidx=cidx+1;cr{cidx}=cp_row(z,cal.name,method,c.alpha(ai),o.rHat,alg{1});
      end
     end
    end
   end
   audit.branchAlphaViolations=audit.branchAlphaViolations+nnz(diff(counts,1,3)>0);
   audit.er3VsEr1Violations=audit.er3VsEr1Violations+nnz(counts(:,:,:,3)<counts(:,:,:,2));
   if strcmp(family,'cp')
    for alg={'cpca','hope'}
     cidx=cidx+1;cr{cidx}=cp_row(z,cal.name,'oracle',NaN,3,alg{1});
    end
   end
  end
 end
 fprintf('Collected %s: %d samples.\n',family,n);
end
assert(audit.branchAlphaViolations==0 && audit.er3VsEr1Violations==0 && audit.nonpositiveEdge==0);
R=struct2table([rr{1:ridx}]);C=struct2table([cr{1:cidx}]);
writetable(R,fullfile(c.out,'replicate_results.csv'));writetable(C,fullfile(c.out,'reconstruction_replicates.csv'));
save(fullfile(c.out,'selection_results.mat'),'R','C','calibration','audit','c','-v7');
f=fopen(fullfile(c.out,'validation_summary.json'),'w');fprintf(f,'%s',jsonencode(audit,PrettyPrint=true));fclose(f);
erv6.summarize(R,C,c);fprintf('All selectors collected: %d rank records, %d reconstruction records.\n',height(R),height(C));
end
function r=cp_row(z,tier,method,alpha,R,alg)
if R==0
 angle=1;hs=z.zeroHS;status='zero_reconstruction';iterations=0;converged=1;source='exact_zero_loss';
else
 f=z.fixedFits([z.fixedFits.fitRank]==R & strcmp({z.fixedFits.algorithm},alg));
 assert(numel(f)==1,'Missing actual CP fit for rep %d rank %d %s',z.rep,R,alg);
 angle=f.angle;hs=f.signalHS;status=f.status;iterations=f.iterations;converged=f.converged;source='audited_same_sample_fixed_rank_fit';
end
r=struct('rep',z.rep,'seed',z.seed,'tier',tier,'method',method,'alpha',alpha,'algorithm',alg,'fitRank',R,'targetRank',3,'correct',R==3, ...
 'angle',angle,'signalHS',hs,'logAngle',log(max(angle,1e-12)),'logSignalHS',log(max(hs,1e-12)), ...
 'iterations',iterations,'converged',converged,'iterationLimit',iterations>=200,'status',status,'finite',isfinite(angle)&&isfinite(hs),'source',source);
end
