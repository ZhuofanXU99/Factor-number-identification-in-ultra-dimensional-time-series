function [pools,rows]=calibrations(includeExtended)
c=erv6.config;if nargin<1,includeExtended=true;end
pools=cell(1,4);rr={};
for s=1:4
 old=load(fullfile(c.root,'inputs',sprintf('calibration_actual_s%d.mat',s)),'bundle');M0=old.bundle.M(:);assert(numel(M0)==999);
 eta=[];sec=0;
 for b=1:100
  q=load(fullfile(c.out,'goe',sprintf('job_%05d.mat',(s-1)*100+b)),'result');eta=[eta q.result.eta];sec=sec+q.result.seconds;
 end
 assert(numel(eta)==c.M);M=M0;
 if includeExtended
  for b=1:900
   q=load(fullfile(c.out,'actual_extra',sprintf('job_%05d.mat',(s-1)*900+b)),'result');M=[M;q.result.M(:)];
  end
  assert(numel(M)==c.Bextended);
 end
 pools{s}=struct('T',c.T(s),'Moriginal',M0,'Mextended',M,'eta',eta,'goeSeconds',sec,'actualOriginalSeconds',sum(old.bundle.seconds));
 names={'historical','goe_refined','refined'};Bs=[999 999 9999];ms=[500 99999 99999];nt=2+includeExtended;
 for tier=1:nt
  B=Bs(tier);m=ms(tier);K=(B+1)-floor((B+1)./c.den);J=ceil(m./c.den);
  sm=sort(M(1:B));se=sort(eta(1:m));ridge=max(c.T(s)^(-2/3)/2,sm(K));xi=se(J);
  pools{s}.tier(tier)=struct('name',names{tier},'B',B,'m',m,'logC',ridge,'erXi',xi,'K',K,'J',J);
  for a=1:3
   rr{end+1}=struct('tier',names{tier},'size',s,'T',c.T(s),'d',prod(c.dims(s,:)),'H',24,'alpha',c.alpha(a), ...
    'actualB',B,'goeM',m,'logOrderIndex',K(a),'erOrderIndex',J(a),'qLog',sm(K(a)),'floor',c.T(s)^(-2/3)/2, ...
    'c',ridge(a),'floorActive',ridge(a)>sm(K(a)),'xi',xi(a),'epsilon',1-xi(a), ...
    'actualSeedBase',c.calSeedBase,'goeSeedBase',c.goeSeedBase,'quantileMethod','integer_order_statistic');
  end
 end
end
rows=struct2table([rr{:}]);writetable(rows,fullfile(c.out,'calibration_summary.csv'));
save(fullfile(c.out,'calibration_pools.mat'),'pools','-v7');
end
