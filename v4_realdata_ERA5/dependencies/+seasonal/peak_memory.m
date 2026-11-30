function mib=peak_memory()
mib=NaN;p=sprintf('/proc/%d/status',feature('getpid'));if isfile(p),s=fileread(p);v=regexp(s,'VmHWM:\s+(\d+)\s+kB','tokens','once');if ~isempty(v),mib=str2double(v{1})/1024;end,end
end
