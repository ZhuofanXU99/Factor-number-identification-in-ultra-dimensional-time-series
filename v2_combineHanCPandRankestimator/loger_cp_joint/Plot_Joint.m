function Plot_Joint(resultOrFolder)
%PLOT_JOINT Recreate all figures from a result structure or output folder.
if ischar(resultOrFolder) || isstring(resultOrFolder)
    s=load(fullfile(resultOrFolder,'joint_results.mat'),'bundle'); s.bundle.cfg.outputDir=char(resultOrFolder); resultOrFolder=s.bundle;
end
logercp.plots(resultOrFolder);
end
