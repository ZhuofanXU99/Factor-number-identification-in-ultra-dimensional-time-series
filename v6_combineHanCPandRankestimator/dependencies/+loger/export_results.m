function export_results(result)
%EXPORT_RESULTS Human-readable CSV summaries, paths, calibration and theory.
root=result.cfg.outputDir;
writetable(rows2table(result.records),fullfile(root,'replicates.csv'));
writetable(rows2table(result.summary),fullfile(root,'summary.csv'));
if ~isempty(result.paired)
    writetable(rows2table(result.paired),fullfile(root,'paired_ridges.csv'));
end
cal=rmfield(result.calibrations,'maxima');
writetable(rows2table(cal),fullfile(root,'calibration.csv'));
maxRows={};
for c=1:numel(result.calibrations)
    a=result.calibrations(c);
    for b=1:a.B
        maxRows{end+1}=struct('sizeId',a.sizeId,'method',a.method,'draw',b,'maximum',a.maxima(b)); %#ok<AGROW>
    end
end
writetable(rows2table([maxRows{:}]),fullfile(root,'calibration_maxima.csv'));
lagRows={};
for i=1:numel(result.paths)
    p=result.paths(i);
    for h=1:numel(p.path)
        row=rmfield(p.path(h),{'ratiosPlus','ratiosMinus'});
        row.group=p.group; row.rep=p.rep; row.calibration=p.calibration; row.variant=p.variant;
        lagRows{end+1}=row; %#ok<AGROW>
    end
end
writetable(rows2table([lagRows{:}]),fullfile(root,'lag_paths.csv'));
theoryRows={}; designRows={};
for i=1:numel(result.theory)
    item=result.theory(i); a=item.audit;
    row=rmfield(a,'path'); row.group=item.group; row.caseName=item.caseName;
    designRows{end+1}=row; %#ok<AGROW>
    for h=1:numel(a.path)
        row=rmfield(a.path(h),{'upper','lowerMagnitude'});
        row.group=item.group; row.caseName=item.caseName;
        theoryRows{end+1}=row; %#ok<AGROW>
    end
end
writetable(rows2table([designRows{:}]),fullfile(root,'identification_audit.csv'));
writetable(rows2table([theoryRows{:}]),fullfile(root,'theory_paths.csv'));
fid=fopen(fullfile(root,'RUN_METADATA.txt'),'w');
if fid<0, error('loger:Export','Cannot write metadata.'); end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'Code: %s\nMATLAB: %s\nProfile: %s\n',result.cfg.codeVersion,version,result.cfg.profile);
fprintf(fid,'All summary accuracy denominators include terminal and degenerate samples.\n');
fprintf(fid,'MC standard errors condition on the shared calibration sample.\n');
fprintf(fid,'GOE independent-lag calibration is a benchmark, not a matching-noise guarantee.\n');
fprintf(fid,'Post-stop paths are diagnostics and do not alter the forward decision.\n');
fprintf(fid,'Load MAT results as S=load(...); result=S.bundle.\n');
end

function tab=rows2table(rows)
% AsArray preserves one record per struct even with empty text fields.
tab=struct2table(rows,'AsArray',true);
end
