function check_comparison(includeR)
%CHECK_COMPARISON Validate the designs, shared samples and optional R bridge.
if nargin==0, includeR=true; end
root=setup_comparison();
u=comparison_design('ultra'); x=comparison_design('extreme'); h=comparison_design('high');
assert(height(u)==20 && height(x)==3 && height(h)==24)
assert(sum(u.reps)+2*sum(x.reps)==1300 && sum(h.reps)==2400)
assert(all(u.caseId(u.rho>0)==1 & u.sizeId(u.rho>0)==1))
assert(all(x.caseId==1 & (x.sizeId==1 | x.rho==0)))
assert(height(unique(h(:,{'n','phi','s','rho'})))==24)
s=study_sample(1,1,1);
[T,offset]=replay_factors(s);
for g=[1 4]
    K=sample_signal(s,g,.75);
    Y=replay_observations(s,T,offset,g,.75);
    Q=s.Qbase+(s.Z+K)'*(s.Z+K);
    assert(norm(Y'*Y-Q,'fro')/norm(Q,'fro')<1e-10)
    clear Y
end
edge=calibrate_comparison(160);
[~,~,P,err]=onepair(1,1,0,edge,true);
assert(all(err(:)<1e-9))
empty=t3rank([],[],[],P.dim,P.K,P.ridge);
assert(empty.allZero && empty.rank==1)
design_t3(2,0); design_t3(1,.75);
if includeR
    work=tempname(fullfile(root,'.runtime')); mkdir(work);
    cleanup=onCleanup(@() rmdir(work,'s'));
    call_backend(root,work,'check',[]);
    disp(fileread(fullfile(work,'backend.log')))
    [r,info]=paired_draw(root,'high',h(1,:),1,calibrate_comparison(376));
    assert(isfinite(r.er3) && isfinite(r.logER) && numel(info.md5)==32)
end
disp('Comparison checks passed.')
end
