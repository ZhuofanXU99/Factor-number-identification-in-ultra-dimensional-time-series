function call_backend(root,work,task,args)
% Run the R entry synchronously, except when MATLAB must answer RPCs.
if ~isunix, error('Use a Linux MATLAB session for the MATLAB/R comparison.'); end
program=fullfile(root,'R','backend.sh');
logfile=fullfile(work,'backend.log');
quote=@(s) [char(39) strrep(s,char(39),char([39 34 39 34 39])) char(39)];
command=sprintf('bash %s %s %s %s%s > %s 2>&1 </dev/null', ...
    quote(program),quote(root),quote(work),task,sprintf(' %d',args),quote(logfile));
if strcmp(task,'proxy'), command=[command ' &']; end
[status,msg]=system(command);
if status~=0
    if isfile(logfile), msg=fileread(logfile); end
    error('comparison:backend','%s',msg)
end
end
