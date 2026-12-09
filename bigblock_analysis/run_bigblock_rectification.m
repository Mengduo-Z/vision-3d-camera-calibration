function run_bigblock_rectification(photoDir,outDir,freeze)
% Resample using existing per-frame poses, or a fixed unloaded pose per view.
here=fileparts(mfilename('fullpath')); repo=fileparts(here);
if nargin<1 || isempty(photoDir), photoDir=fullfile(repo,'photo_bigblock_water'); end
if nargin<2, outDir=[]; end
if nargin<3, freeze=false; end
addpath(fullfile(repo,'water_analysis'));
run_water_rectification(photoDir,outDir,freeze,here,14);
end
