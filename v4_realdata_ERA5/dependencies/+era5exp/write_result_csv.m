function write_result_csv(rows,path)
%WRITE_RESULT_CSV Write scalar fields while excluding large prediction arrays.
if isempty(rows), return; end
keep=rows; for i=1:numel(keep), if isfield(keep(i),'prediction'), keep(i)=rmfield(keep(i),'prediction'); end, end
writetable(struct2table(keep,'AsArray',true),path);
end
