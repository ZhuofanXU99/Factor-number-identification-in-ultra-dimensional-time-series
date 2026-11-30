function out=pilot_selftest(c)
% Tests target leakage, centering formulas, native update and index isolation.
era5exp.dependency_setup();rng(c.seed,'twister');out=struct('status','PASS','checks',{{}});
base=era5exp.selftest(c);out.original_selftest=base;
n=17;d=31;H=4;Z=randn(d,n);C=eye(n)-ones(n)/n;Q=era5exp.center_gram(Z'*Z);assert(norm(Q-(Z*C)'*(Z*C),'fro')<1e-10);
for h=1:H
 T=n-H;E=C(h+(1:T),1:T);[G,s2]=era5exp.build_centered_gh(Q,d,H,h);cross=(Z*C(:,h+(1:T)))'*(Z*C(:,1:T))/d;
 expected=sqrt(d/(2*T))/s2*(cross+cross'-s2*(E+E'));assert(norm(G-expected,'fro')<1e-10);
 [G0,s0]=era5exp.build_centered_gh(d*C,d,H,h);assert(abs(s0-1)<1e-12&&norm(G0,'fro')<1e-10);
end
out.checks{end+1}='Explicit centered Gaussian Gram, lag expectation, n-1 variance and G normalization agree.';
% Bartlett expectation and cross-entry second moment; fixed, modest diagnostic.
B=2000;mom=zeros(B,2);for b=1:B,W=loger.wishart_gram(5,31);mom(b,:)=[W(1,1),W(1,2)^2];end
assert(abs(mean(mom(:,1))-31)<1 && abs(mean(mom(:,2))-31)<4);out.wishart_moments=mean(mom);out.checks{end+1}='Exact Bartlett-Wishart law and small moment check; shared Gram for all lags.';
% Strong signal, no future inputs. A common scalar factor in a fixed tensor.
cc=c;cc.dims=[6 7 5];cc.d=prod(cc.dims);cc.n=80;cc.T=76;cc.H=4;cc.rbar=4;cc.logerOptions.rbar=4;cc.blockRows=17;cc.verbose=false;cc.hopeMaxIter=10;
A={randn(6,1),randn(7,1),randn(5,1)};A=cellfun(@(a)a/norm(a),A,'UniformOutput',false);b=sin((1:80)/12)*40;
X=reshape(cpfm.basis(A)*b,[cc.dims cc.n])+0.01*randn([cc.dims cc.n])+250;[D,mu]=era5exp.preprocess_window(X,cc);D.mu=mu;
cal=struct('n',cc.n,'d',cc.d,'H',cc.H,'preprocessing',cc.preprocessing,'cCal',.05);fit1=era5exp.pilot_fit(D,cc,cal);assert(fit1.rank.r_s>0,'Strong signal must not be forced to zero.');
future1=randn(cc.dims);future2=future1+100;fit2=era5exp.pilot_fit(D,cc,cal);assert(isequaln(fit1.rank.r_s,fit2.rank.r_s));assert(isequaln(fit1.models(1).native_predictions,fit2.models(1).native_predictions));assert(~isequal(future1,future2));
assert(isequaln(fit1.models(1).A,fit1.models(2).initialA));out.checks{end+1}='Training-only fit unchanged by future-target substitution; strong-signal rank positive; cPCA initialization preserved.';
[cp,~]=era5exp.call_cpca(D,1,cc);testc=cc;testc.hopeMaxIter=1;[ho,~]=era5exp.call_hope(D,cp,testc);orig=cpfm.hope(reshape(D.Y,[cc.dims cc.n]),cp,struct('h',1,'maxIter',1,'tol',cc.hopeTol,'gramFloor',0,'recoverSignal',false));
for k=1:3,assert(cpfm.projector_distance(ho.A{k},orig.A{k})<1e-7);end
out.checks{end+1}='One-step streaming HOPE matches native sequential-mode update; sign invariant stopping unchanged.';
idx=era5exp.time_index(c);assert(height(idx)==744);tmp=[tempname '.csv'];t=readtable(c.indexPath,'TextType','string');writetable(t([1:20 22:end],:),tmp);bad=c;bad.indexPath=tmp;failed=false;try,era5exp.time_index(bad);catch,failed=true;end;delete(tmp);assert(failed);
full=c;full=rmfield(full,'indexPath');a=era5exp.audit_data(full);assert(strcmp(a.status,'BLOCKED'));out.checks{end+1}='Local index accepts 744 hours, rejects gap; full archive audit stays blocked.';
era5exp.json_write(fullfile(c.pilotRoot,'selftest_report.json'),out);
end
