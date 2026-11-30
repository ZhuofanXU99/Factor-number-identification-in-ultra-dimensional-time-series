function [out,path] = scan_method(sp,method,alphaIndex,cal,rbar,pairTol)
%SCAN_METHOD Apply one method/alpha to a cached two-sided spectrum.
% method is 'loger', 'er1', or 'er3'.  Every lag is evaluated and retained.
H = size(sp.upper,1); path = repmat(struct('lag',0,'rPlus',0,'rMinus',0, ...
    'chi',Inf,'pairAccepted',false,'branchStatusPlus','','branchStatusMinus','', ...
    'lowerDet',0,'upperDet',0),1,H);
if isfield(sp,'degenerate') && sp.degenerate
    out=struct('rHat',0,'stopLag',H,'accepted',false,'status','degenerate_input', ...
        'rPlusStop',0,'rMinusStop',0,'lowerDet',0,'upperDet',0,'anyNoPlateau',false, ...
        'anyConfirmedAtCap',false,'alphaIndex',alphaIndex,'xi',NaN,'c',NaN,'method',method,'runLength',NaN);
    for h=1:H
        path(h).lag=h;path(h).branchStatusPlus='degenerate_input';path(h).branchStatusMinus='degenerate_input';
        path(h).isStop=h==H;path(h).postStop=false;
    end
    return
end
if strcmp(method,'loger')
    c = cal.logC(alphaIndex); xi = NaN; K = NaN;
else
    xi = cal.erXi(alphaIndex); c = NaN; K = strcmp(method,'er3')*2+1;
end
for h = 1:H
    if strcmp(method,'loger')
        [rp,~,~,spst] = loger_branch_v6(sp.upper(h,:),c,rbar);
        [rm,~,~,smst] = loger_branch_v6(sp.lower(h,:),c,rbar);
    else
        [rp,spst] = er_branch(sp.upper(h,:),xi,rbar,K);
        [rm,smst] = er_branch(sp.lower(h,:),xi,rbar,K);
    end
    if rp ~= rm
        chi = Inf;
    elseif rp == 0
        chi = 0;
    else
        chi = max(abs(sp.upper(h,1:rp)-sp.lower(h,1:rp)));
    end
    path(h).lag=h; path(h).rPlus=rp; path(h).rMinus=rm; path(h).chi=chi;
    path(h).pairAccepted=chi <= pairTol;
    path(h).branchStatusPlus=spst; path(h).branchStatusMinus=smst;
    path(h).lowerDet=max(rp,rm); path(h).upperDet=rp+rm;
end
stopLag=H; accepted=false; status='terminal'; rHat=max(path(H).rPlus,path(H).rMinus);
for h=1:H
    if path(h).pairAccepted
        stopLag=h; accepted=true; status='accepted'; rHat=path(h).rPlus; break
    end
end
u=[path.upperDet]; l=[path.lowerDet];
lowerDet=max(max(l),max(u)-min(u)); upperDet=max(u);
out=struct('rHat',rHat,'stopLag',stopLag,'accepted',accepted,'status',status, ...
    'rPlusStop',path(stopLag).rPlus,'rMinusStop',path(stopLag).rMinus, ...
    'lowerDet',lowerDet,'upperDet',upperDet,'anyNoPlateau', ...
    any(strcmp({path.branchStatusPlus},'no_plateau_cap') | strcmp({path.branchStatusMinus},'no_plateau_cap')),...
    'anyConfirmedAtCap',any(strcmp({path.branchStatusPlus},'confirmed_at_cap') | ...
    strcmp({path.branchStatusMinus},'confirmed_at_cap')),'alphaIndex',alphaIndex, ...
    'xi',xi,'c',c,'method',method,'runLength',K);
for h=1:H
    path(h).isStop=(h==stopLag); path(h).postStop=(h>stopLag);
end
end
