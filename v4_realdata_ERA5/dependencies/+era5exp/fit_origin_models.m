function fit=fit_origin_models(D,c,cal)
%FIT_ORIGIN_MODELS Fit rank, cPCA/HOPE, fixed-rank and EOF models once.
% The returned object is independent of AR order and can be reused for p=1,6,24.
% Production callers (rolling validation and direct single-origin analysis)
% must be self-contained; do not rely on Run_ERA5('selftest') having run
% first in the same MATLAB process.
era5exp.dependency_setup();
[rank,rankDiag]=era5exp.call_loger(D,c,cal); rs=rank.r_s; fit=struct('rank',rank,'rankDiag',rankDiag,'selectedRank',rs,'models',struct('name',{},'kind',{},'status',{},'A',{},'U',{},'scores',{},'rank',{},'details',{}));
fit.models(end+1)=model('LOGER_CPCA','cpca',era5exp.call_cpca(D,rs,c),rs);
fit.models(end+1)=model('LOGER_HOPE','hope',era5exp.call_hope(D,fit.models(1),c),rs);
fit.models(end+1)=model('FIXED4_CPCA','cpca',era5exp.call_cpca(D,4,c),4);
fit.models(end+1)=model('FIXED4_HOPE','hope',era5exp.call_hope(D,fit.models(3),c),4);
fit.models(end+1)=model('EOF_LOGER','eof',era5exp.fit_eof(D,rs),rs);
end
function z=model(name,kind,x,r)
% Normalize all backends to one struct schema.  cPCA, HOPE and EOF expose
% different diagnostic fields; keeping those in a nested details field
% avoids MATLAB's strict struct-array field matching while preserving them.
z=struct('name',name,'kind',kind,'status','failed','A',[],'U',[],'scores',[],'rank',r,'details',x);
if isstruct(x)
 if isfield(x,'status'),z.status=x.status;end
 if (strcmp(kind,'cpca')||strcmp(kind,'hope')) && isfield(x,'A'),z.A=x.A;end
 if strcmp(kind,'eof') && isfield(x,'U'),z.U=x.U;end
 if strcmp(kind,'eof') && isfield(x,'scores'),z.scores=x.scores;end
 if isfield(x,'rank'),z.rank=x.rank;end
end
end
