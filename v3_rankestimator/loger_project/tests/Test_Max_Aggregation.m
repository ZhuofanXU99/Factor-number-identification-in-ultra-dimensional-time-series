function report = Test_Max_Aggregation()
%TEST_MAX_AGGREGATION Mathematical boundary/control-flow/cache regression.
o=loger.options(); o.rbar=4;
sp=struct('T',20,'H',3,'sigma2hat',1,'fallbackCount',0, ...
    'methods',{{'full','full','full'}},'seconds',[0 0 0],'degenerate',false);
one=2*exp([1 0 0 0 0]); four=2*exp([1 1 1 1 0]);
sp.upper=repmat(one,3,1); sp.lowerMagnitude=repmat(four,3,1);
modes={'min','avgceil','max'}; expected=[1 3 4]; paths=cell(1,3);
for k=1:3
    o.rank_aggregation=modes{k}; [a,paths{k}]=loger.scan_spectra(sp,.01,o);
    assert(a.rs==expected(k) && strcmp(a.status,'terminal') && a.stopLag==3);
end
assert(isequaln(paths{1},paths{2}) && isequaln(paths{1},paths{3}));
% Early high count must never replace the terminal count.
sp.upper(1,:)=four; sp.lowerMagnitude(1,:)=2*exp([1 1 1 0 0]);
sp.upper(3,:)=one; sp.lowerMagnitude(3,:)=2*exp([1 1 0 0 0]);
[a,~]=loger.scan_spectra(sp,.01,o); assert(a.rs==2 && ~a.accepted);
% Equal counts with failed spectral pairing remain terminal.
sp.upper=repmat(one,3,1); sp.lowerMagnitude=repmat(2*exp([.6 0 0 0 0]),3,1);
for k=1:3
    o.rank_aggregation=modes{k}; a=loger.scan_spectra(sp,.01,o);
    assert(a.rs==1 && strcmp(a.status,'terminal'));
end
% Acceptance exactly at H is accepted, not terminal.
sp.lowerMagnitude(3,:)=one;
for k=1:3
    o.rank_aggregation=modes{k}; a=loger.scan_spectra(sp,.01,o);
    assert(a.rs==1 && a.accepted && a.stopLag==3);
end
% A one-sided zero may only trigger terminal aggregation, not early exit.
sp.upper=repmat(one,3,1); sp.lowerMagnitude=repmat([2 1 0 -1 -2],3,1);
a=loger.scan_spectra(sp,.01,o); assert(a.rs==1 && ~a.accepted);
sp.upper=sp.lowerMagnitude; a=loger.scan_spectra(sp,.01,o);
assert(a.rs==0 && a.accepted && a.stopLag==1);
sp.degenerate=true; a=loger.scan_spectra(sp,.01,o);
assert(a.rs==0 && strcmp(a.status,'degenerate_input'));
% All legal count pairs, ordering and positivity equivalence.
[x,y]=ndgrid(0:8,0:8);
lo=loger.aggregate_branches(x,y,'min'); av=loger.aggregate_branches(x,y,'avgceil'); hi=loger.aggregate_branches(x,y,'max');
assert(all(lo(:)<=av(:) & av(:)<=hi(:)) && isequal(av>0,hi>0));
assert(loger.aggregate_branches(1,4)==4);
for value={-1,NaN,1.5}
    caught=false; try, loger.aggregate_branches(value{1},0); catch, caught=true; end
    assert(caught);
end
c=loger.config(); s1=loger.run_signature(c); c.estimator.rank_aggregation='min';
s2=loger.run_signature(c); assert(~isequaln(s1,s2));
report=struct('passed',true,'groups',9,'version',version,'estimator_version',loger.estimator_version());
disp(report);
end
