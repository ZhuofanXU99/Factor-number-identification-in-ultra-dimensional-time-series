% Native source/figure/metadata checks; run after result generation.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); deps=Setup_LogER_CP(); folders={'smoke','han','uhd','uhd_positive_ar'};
for f=1:numel(folders)
 root=fullfile(deps.jointRoot,'results',folders{f});
 if ~exist(fullfile(root,'joint_results.mat'),'file'), continue; end
 files=dir(fullfile(root,'figures','*.fig'));
 for j=1:numel(files)
  h=openfig(fullfile(files(j).folder,files(j).name),'invisible'); assert(isgraphics(h)); close(h);
 end
 fprintf('%s: reopened %d FIG artifacts.\n',folders{f},numel(files));
end
files=[dir(fullfile(deps.jointRoot,'*.m'));dir(fullfile(deps.jointRoot,'+logercp','*.m'))];
for j=1:numel(files)
 messages=checkcode(fullfile(files(j).folder,files(j).name),'-id');
 fprintf('%s: %d analyzer messages\n',files(j).name,numel(messages));
 for k=1:numel(messages), fprintf(' L%d %s: %s\n',messages(k).line,messages(k).id,messages(k).message); end
end
