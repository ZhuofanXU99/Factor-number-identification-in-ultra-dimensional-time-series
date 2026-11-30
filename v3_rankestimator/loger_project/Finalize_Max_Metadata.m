function Finalize_Max_Metadata()
%FINALIZE_MAX_METADATA Explicit current and archived configs, no new statistics.
root=fileparts(mfilename('fullpath')); base=fileparts(fileparts(root));
for profile={'paper','stress'}
 dst=fullfile(root,'results',[profile{1},'_max_v3']); file=fullfile(dst,'replay_max_v3.mat');
 s=load(file,'cfg','R'); cfgMax=s.cfg; cfgMax.codeVersion=loger.estimator_version();
 cfgMax.estimator.rank_aggregation='max'; cfgMax.outputDir=dst;
 signatureMax=loger.run_signature(cfgMax);
 save(file,'cfgMax','signatureMax','-append');
 writejson(fullfile(dst,'configuration_max_v3.json'),cfgMax);
 seeds=unique(s.R(:,{'caseName','sizeId','replicate_id','data_seed','source_record_hash','config_hash'}));
 writetable(seeds,fullfile(dst,'seed_manifest_max_v3.csv'));
end
jr=fullfile(base,'v3_combineHanCPandRankestimator','loger_cp_joint'); addpath(jr); deps=Setup_LogER_CP();
for profile={'uhd_positive_ar','uhd'}
 dst=fullfile(jr,'results',[profile{1},'_max_v3']); file=fullfile(dst,'joint_replay_max_v3.mat');
 s=load(file,'c','R'); cfgMax=s.c; cfgMax.version='logercp-2.0.0-max'; cfgMax.deps=deps;
 cfgMax.rankOptions.rank_aggregation='max'; cfgMax.outputDir=dst;
 cfgMax.calibrationRelativeDir=fullfile('legacy_inputs','paper_codex_v1');
 signatureMax=logercp.signature(cfgMax); save(file,'cfgMax','signatureMax','-append');
 writejson(fullfile(dst,'configuration_max_v3.json'),cfgMax);
 seeds=unique(s.R(:,{'jobId','replicate_id','data_seed','source_record_hash','config_hash'}));
 writetable(seeds,fullfile(dst,'seed_manifest_max_v3.csv'));
end
end
function writejson(file,value)
fid=fopen(file,'w'); assert(fid>=0); clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',jsonencode(value,PrettyPrint=true));
end
