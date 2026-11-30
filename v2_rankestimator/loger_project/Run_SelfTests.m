function report = Run_SelfTests()
%RUN_SELFTESTS Run native MATLAB assertions and write a validation report.
root=fileparts(mfilename('fullpath')); addpath(root); addpath(fullfile(root,'tests'));
report=Test_LogER();
folder=fullfile(root,'validation');
if ~exist(folder,'dir'), mkdir(folder); end
loger.save_atomic(fullfile(folder,'matlab_selftest.mat'),report);
fid=fopen(fullfile(folder,'matlab_selftest.txt'),'w');
if fid<0, error('loger:ReportWrite','Cannot write the MATLAB self-test report.'); end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'PASS: %d test groups, MATLAB %s, %s\n',report.groups,report.matlabVersion,report.date);
fprintf('PASS: %d native test groups.\n',report.groups);
end
