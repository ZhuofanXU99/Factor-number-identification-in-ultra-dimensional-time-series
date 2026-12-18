function run_comparison(suite,reps,ids)
%RUN_COMPARISON Run paired comparisons, checkpointing each completed job.
% Examples: run_comparison('high',1,1); run_comparison('ultra',1:5,[1 5])
% With no arguments run all three suites. Use disjoint jobs across processes.
if nargin==0
    for name={'high','extreme','ultra'}, run_comparison(name{1}); end
    return
end
suite=validatestring(suite,{'ultra','extreme','high'});
D=comparison_design(suite);
if nargin<2 || isempty(reps), reps=1:D.reps(1); end
if nargin<3 || isempty(ids), ids=D.id; end
validateattributes(reps,{'numeric'},{'vector','integer','positive','<=',D.reps(1)})
validateattributes(ids,{'numeric'},{'vector','integer','positive','<=',height(D)})
root=setup_comparison();
folder=fullfile(root,'results',suite);
if ~isfolder(folder), mkdir(folder); end
for id=ids(:)'
    d=D(id,:);
    edge=calibrate_comparison(d.n-24);
    for b=reps(:)'
        filename=sprintf('c%02d_b%03d.mat',id,b);
        dst=fullfile(folder,filename);
        if isfile(dst), continue; end
        fprintf('%s %s\n',suite,filename)
        [rows,diagnostics]=paired_draw(root,suite,d,b,edge);
        tmp=[tempname(folder) '.mat'];
        save(tmp,'rows','diagnostics','-v7');
        movefile(tmp,dst);
    end
end
end
