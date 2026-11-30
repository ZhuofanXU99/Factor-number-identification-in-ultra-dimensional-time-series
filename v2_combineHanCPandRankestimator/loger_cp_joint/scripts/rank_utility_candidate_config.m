function c = rank_utility_candidate_config(strengthScale,stage)
%RANK_UTILITY_CANDIDATE_CONFIG Proposed design, not an executed success claim.
% Keep UHD geometry, all-strong rank 3, noise, HS definitions and Han updates.
% strengthScale multiplies a (hence w^2), not w. Prespecified choices: 2 or 4.
% Pilot and confirmation use disjoint new seeds; scales are paired within stage.
% Do not choose the configuration by minimizing HS on the confirmation sample.
if nargin<1, strengthScale=2; end
if nargin<2, stage='pilot'; end
assert(ismember(strengthScale,[2 4]),'Use the prespecified scale 2 or 4.');
stage=validatestring(stage,{'pilot','confirmation'});
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
deps=Setup_LogER_CP(); c=logercp.config('uhd',deps);
c.phi=[.65 .55 .45]; c.uhdOptions.h=1;
c.a=strengthScale*[2.4 2.2 2.0];
if strcmp(stage,'pilot')
    c.nRepUHD=20; c.seedBase=c.seedBase+100000;
else
    c.nRepUHD=100; c.seedBase=c.seedBase+200000;
end
c.outputDir=fullfile(root,'results',sprintf('uhd_positive_ar_a%d_%s',strengthScale,stage));
c.designDescription=sprintf(['Candidate, not original P1: positive AR [.65 .55 .45], ' ...
    'h=1, a=%d*[2.4 2.2 2.0], %s; independent seeds from existing experiments'],strengthScale,stage);
logercp.validate(c);
end
