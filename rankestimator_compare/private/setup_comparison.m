function root=setup_comparison()
root=fileparts(fileparts(mfilename('fullpath')));
erRoot=fullfile(fileparts(root),'rankestimator');
addpath(erRoot,fullfile(erRoot,'dependencies'));
assert(strcmp(which('er_estimator'),fullfile(erRoot,'er_estimator.m')), ...
    'A different er_estimator shadows the repository implementation.')
for path={'results','calibration','.runtime'}
    name=fullfile(root,path{1});
    if ~isfolder(name), mkdir(name); end
end
end
