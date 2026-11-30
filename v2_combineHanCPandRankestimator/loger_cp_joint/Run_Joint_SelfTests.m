function report = Run_Joint_SelfTests(deps)
%RUN_JOINT_SELFTESTS Native checks of the NEW bridge; dependency reports stay intact.
Setup_LogER_CP(deps.logerRoot,deps.hanRoot);
root=fileparts(mfilename('fullpath')); addpath(fullfile(root,'tests'));
report=Test_Joint(deps);
report.extended=Test_Joint_Extended(deps); report.groups=report.groups+report.extended.groups;
folder=fullfile(root,'validation'); if ~exist(folder,'dir'), mkdir(folder); end
logercp.save_atomic(fullfile(folder,'matlab_joint_selftest.mat'),report);
fid=fopen(fullfile(folder,'matlab_joint_selftest.txt'),'w'); assert(fid>=0);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'PASS: %d groups. MATLAB %s. %s\n',report.groups,version,datestr(now,30));
fprintf('PASS: %d joint-project test groups.\n',report.groups);
end
