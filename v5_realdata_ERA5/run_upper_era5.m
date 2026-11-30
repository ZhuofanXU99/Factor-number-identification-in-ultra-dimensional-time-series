function run_upper_era5()
% Run the v5 ERA5 upper-bound-rank experiment using frozen v4 data blocks.
% The v4 tree is read-only for results; all new outputs go to this v5 tree.
v4='/home/xuzf/Projects_v1/CP_TimeSeries_Exp/v4_realdata_ERA5';
v5='/home/xuzf/Projects_v1/CP_TimeSeries_Exp/v5_realdata_ERA5';
addpath(v4); addpath(fullfile(v4,'dependencies'));
names={'DJF','MAM','JJA','SON'};
for q=1:numel(names)
    name=names{q}; fprintf('V5_UPPER_START %s\n',name);
    c=eastasia.config();
    [D,bg,inputSignature]=eastasia.prepare(c,name);
    cal=eastasia.finalize_calibration(c,name); %#ok<NASGU>
    srcfolder=fullfile(v4,'results',name); folder=fullfile(v5,'results',name,'upper_rank');
    if ~isfolder(folder), mkdir(folder); end
    rankdiag=jsondecode(fileread(fullfile(srcfolder,'rank_diagnostics.json')));
    ranklog=rankdiag.rank; if isfield(ranklog,'rs'), logerRank=ranklog.rs; else, logerRank=ranklog.r_hat; end
    boundTable=readtable(fullfile(v5,'bounds','ERA5_combined_bounds.csv'));
    upper=boundTable.U_star(strcmp(boundTable.dataset,name));
    manifest=struct('status','RUNNING','dataset',name,'rank_source','combined_upper_bound',...
        'upper_bound',upper,'loger_rank',logerRank,'source_v4',srcfolder,'input_signature',inputSignature,...
        'formula','L_h=max(rPlus,rMinus), U_h=rPlus+rMinus, L*=max(max L_h,max U_h-min U_h), U*=max U_h');
    era5exp.json_write(fullfile(folder,'run_manifest.json'),manifest);
    copyfile(fullfile(v4,'results',name,'rank_path.csv'),fullfile(folder,'rank_path.csv'));
    copyfile(fullfile(v5,'bounds',sprintf('%s_per_lag_bounds.csv',name)),fullfile(folder,'per_lag_bounds.csv'));
    era5exp.json_write(fullfile(folder,'rank_diagnostics.json'),rankdiag);
    rank=struct('rs',upper,'status','combined_upper_bound','stopLag',ranklog.stopLag,'count_plus',ranklog.count_plus,'count_minus',ranklog.count_minus); %#ok<NASGU>
    ranks=upper;
    % Materialize the verified residual blocks exactly as in v4.
    D.Y=zeros(D.d,D.n);
    for b=1:numel(D.starts)
        ix=D.starts(b)+(0:D.counts(b)-1);
        D.Y(ix,:)=logercp.read_block(D,b);
    end
    D.storage='memory';
    % EOF basis of the requested upper rank.
    t=tic; [T,L]=eig((D.Q+D.Q')/2); [lambda,ii]=sort(real(diag(L)),'descend');
    lambda=lambda(1:upper); T=T(:,ii(1:upper)); V=D.Y*(T./sqrt(lambda)'); F=sqrt(lambda).*T';
    eof_fit_seconds=toc(t); save(fullfile(folder,'eof_basis.mat'),'V','F','lambda','eof_fit_seconds','-v7.3');
    m=base_upper('eof',upper,logerRank); m.status='SUCCESS'; m.fit_seconds=eof_fit_seconds; m.scores=F;
    save(fullfile(folder,'eof.mat'),'m','-v7.3'); clear T L lambda ii F;
    % cPCA upper-rank basis.
    t=tic; o=cpfm.options(struct('h',c.hCP,'tol',c.hopeTol,'maxIter',c.hopeMaxIter,'gramFloor',0,'recoverSignal',false));
    cp=eastasia.cpca(D,upper,o,c.memoryMiB); cp.fit_seconds=toc(t); save(fullfile(folder,'cpca_basis.mat'),'cp','-v7.3');
    A=cellfun(@(a)a(:,1:upper),cp.A,'UniformOutput',false); m=base_upper('cpca_ls',upper,logerRank); m.A=A; m.status='SUCCESS'; m.fit_seconds=cp.fit_seconds;
    try
        [m.scores,info]=era5exp.extract_coefficients(D,A); m.dictionary_rcond=info.rcond;
        U=cpfm.basis(A); rhs=U'*D.Y; G=U'*U; m.ls_normal_residual=norm(G*m.scores-rhs,'fro')/max(1,norm(rhs,'fro'));
    catch ME
        m.status='COEFFICIENT_FAILED'; m.failure_reason=[ME.identifier ': ' ME.message];
    end
    save(fullfile(folder,'cpca_ls.mat'),'m','-v7.3'); clear U rhs G A;
    % HOPE is attempted at the requested rank; the frozen ERA5 pressure mode
    % has dimension 12, so the original full-column-rank rule records 17 as incompatible.
    m=base_upper('hope',upper,logerRank);
    if upper>min(c.dims)
        m.status='INCOMPATIBLE_RANK'; m.failure_reason='Original HOPE requires all mode loadings full column rank; pressure dimension is 12'; m.fit_seconds=0;
    else
        if ~isfield(D,'mode'), D=logercp.cache_dataset(D,'cached',c.memoryMiB); end
        initial=struct('A',{cellfun(@(a)a(:,1:upper),cp.A,'UniformOutput',false)}); t=tic;
        try
            [fit,info]=eastasia.hope(D,initial,c); m.A=fit.A; m.details=info; m.iterations=fit.iterations; m.converged=fit.converged; m.failure_reason=fit.failureReason;
            if strcmp(fit.status,'ok'), m.status='SUCCESS'; elseif strcmp(fit.status,'nonconverged'), m.status='NONCONVERGED'; else, m.status='HOPE_FAILED'; end
            % The rank is above the pressure-mode dimension for this data;
            % this branch is retained for completeness if the configuration changes.
            if any(strcmp(m.status,{'SUCCESS','NONCONVERGED'}))
                B=cellfun(@(a)cpfm.dual(a,0),m.A,'UniformOutput',false); %#ok<NASGU>
                m.scores=logercp.stream_scores(D,B);
            end
        catch ME, m.status='HOPE_FAILED'; m.failure_reason=[ME.identifier ': ' ME.message]; end
        m.fit_seconds=toc(t);
    end
    save(fullfile(folder,'hope.mat'),'m','-v7.3');
    % Evaluate the three fits using the exact v4 scoring definition.
    w=era5exp.weights(c.latitude,c.dims); w=w(:); rows=struct([]);
    for alg={'cpca_ls','hope','eof'}
        z=load(fullfile(folder,[alg{1} '.mat']),'m'); mm=z.m; rows=[rows eval_upper(c,D,bg,mm,w,folder)]; %#ok<AGROW>
    end
    writetable(struct2table(rows),fullfile(folder,'reconstruction_metrics.csv'));
    manifest.status='COMPLETE'; manifest.rank=upper; manifest.loger_rank=logerRank; era5exp.json_write(fullfile(folder,'run_manifest.json'),manifest);
    fprintf('V5_UPPER_COMPLETE %s\n',name);
end
end
function m=base_upper(algorithm,r,logerRank)
m=struct('algorithm',algorithm,'rank',r,'rank_source','combined_upper_bound','loger_reference_rank',logerRank,'status','','failure_reason','','A',{{}},'scores',[],'iterations',0,'converged',false,'fit_seconds',0,'dictionary_rcond',NaN,'ls_normal_residual',NaN);
end
function row=eval_upper(c,D,bg,m,w,folder)
row=struct('dataset',bg.name,'algorithm',m.algorithm,'rank',m.rank,'rank_source',m.rank_source,'status',m.status,'R2',NaN,'weighted_R2',NaN,'RMSE_K',NaN,'weighted_RMSE_K',NaN,'R2_with_background',NaN,'weighted_R2_with_background',NaN,'iterations',m.iterations,'converged',m.converged,'fit_seconds',m.fit_seconds,'dictionary_rcond',m.dictionary_rcond,'ls_normal_residual',m.ls_normal_residual,'failure_reason',m.failure_reason);
if ~any(strcmp(m.status,{'SUCCESS','NONCONVERGED'})), return; end
if strcmp(m.algorithm,'eof'), z=load(fullfile(folder,'eof_basis.mat'),'V'); V=z.V; else, V=cpfm.basis(m.A); end
sse=zeros(D.d,1); for b=1:numel(D.starts), ix=D.starts(b)+(0:D.counts(b)-1); e=D.Y(ix,:)-V(ix,:)*m.scores; sse(ix)=sum(e.^2,2); end
row.R2=1-sum(sse)/sum(bg.energy); row.weighted_R2=1-w'*sse/(w'*bg.energy); row.RMSE_K=sqrt(sum(sse)/(D.d*D.n)); row.weighted_RMSE_K=sqrt(w'*sse/D.n); row.R2_with_background=1-sum(sse)/sum(bg.centered_energy); row.weighted_R2_with_background=1-w'*sse/(w'*bg.centered_energy);
end
