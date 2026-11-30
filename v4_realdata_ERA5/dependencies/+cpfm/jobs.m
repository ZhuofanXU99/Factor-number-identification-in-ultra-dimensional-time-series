function list = jobs(c)
%JOBS One trial produces both cPCA and HOPE, hence Figures 2/3 share data.
template=struct('group',0,'delta',0,'T',0,'w',0,'rep',0,'seed',0);
count=c.replications*(numel(c.deltaGrid)+numel(c.TGrid)*numel(c.wGrid));
list=repmat(template,1,count); j=0; setting=0;
for a=1:numel(c.deltaGrid)
    setting=setting+1;
    for rep=1:c.replications
        j=j+1; list(j)=make(1,c.deltaGrid(a),c.T1,c.w1,rep,setting,c); %#ok<AGROW>
    end
end
for t=1:numel(c.TGrid)
    for w=1:numel(c.wGrid)
        setting=setting+1;
        for rep=1:c.replications
            j=j+1; list(j)=make(2,c.delta2,c.TGrid(t),c.wGrid(w),rep,setting,c); %#ok<AGROW>
        end
    end
end
end
function s=make(group,delta,T,w,rep,setting,c)
s=struct('group',group,'delta',delta,'T',T,'w',w,'rep',rep, ...
    'seed',c.seed+10000*setting+rep);
assert(rep<10000 && s.seed<2^32,'cpfm:Seed','Seed range exhausted.');
end
