function summarize(R,C,c)
% Every dataset remains in the denominator. Quantiles below summarize losses,
% and are not calibration quantiles.
key={'family','caseId','size','T','tier','method','alpha'};
[G,groups]=findgroups(R(:,key));s=cell(height(groups),1);
for i=1:height(groups)
 x=R(G==i,:);r=table2struct(groups(i,:));n=height(x);
 r.N=n;r.correctPct=100*mean(x.correct);r.underPct=100*mean(x.under);r.overPct=100*mean(x.over);
 r.meanRank=mean(x.rHat);r.sdRank=std(x.rHat);r.meanStopLag=mean(x.stopLag);r.sdStopLag=std(x.stopLag);
 r.terminalPct=100*mean(strcmp(x.scanStatus,'terminal'));r.acceptedPct=100*mean(strcmp(x.scanStatus,'accepted'));
 r.noPlateauAnyPct=100*mean(x.noPlateauAny);r.noPlateauStopPct=100*mean(x.noPlateauStop);
 r.noPlateauPlusPct=100*sum(x.noPlateauPlus)/(24*n);r.noPlateauMinusPct=100*sum(x.noPlateauMinus)/(24*n);
 r.lowerDetMean=mean(x.lowerDet);r.upperDetMean=mean(x.upperDet);r.anyPositiveBranchPct=100*mean(x.anyPositiveBranch);
 r.positiveRankPct=100*mean(x.rHat>0);r.numericalFailures=sum(~strcmp(x.numericalStatus,'ok'));
 for k=0:8,r.(sprintf('rank%dCount',k))=sum(x.rHat==k);end
 s{i}=r;
end
S=struct2table([s{:}]);writetable(S,fullfile(c.out,'rank_summary.csv'));
% Oracle alpha is NaN: use alpha key zero solely for grouping.
C.alphaKey=C.alpha;C.alphaKey(isnan(C.alphaKey))=0;
[G,g]=findgroups(C(:,{'tier','method','alphaKey','algorithm'}));s=cell(height(g),1);
for i=1:height(g)
 x=C(G==i,:);r=table2struct(g(i,:));r.alpha=r.alphaKey;r=rmfield(r,'alphaKey');r.N=height(x);r.finiteN=sum(x.finite);
 r.correctPct=100*mean(x.correct);r.iterationLimitPct=100*mean(x.iterationLimit);r.failurePct=100*mean(~x.finite);
 for nm={'angle','signalHS','logAngle','logSignalHS'}
  v=x.(nm{1});r.([nm{1} 'Mean'])=mean(v);r.([nm{1} 'Median'])=median(v);r.([nm{1} 'SD'])=std(v);
  qq=quantile(v,[.25 .75 .9 .95]);r.([nm{1} 'Q25'])=qq(1);r.([nm{1} 'Q75'])=qq(2);r.([nm{1} 'Q90'])=qq(3);r.([nm{1} 'Q95'])=qq(4);
 end
 s{i}=r;
end
writetable(struct2table([s{:}]),fullfile(c.out,'reconstruction_summary.csv'));
end
