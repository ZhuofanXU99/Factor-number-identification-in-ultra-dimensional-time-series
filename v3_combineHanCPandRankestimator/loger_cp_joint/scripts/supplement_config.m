function c=supplement_config
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
deps=Setup_LogER_CP(); c=logercp.config('uhd',deps);
c.phi=[.65 .55 .45]; c.uhdOptions.h=1;
c.outputDir=fullfile(root,'results','uhd_positive_ar');
c.designDescription='Supplement: positive AR [.65 .55 .45], CP h=1; original P1 dimensions/strength/noise';
end
