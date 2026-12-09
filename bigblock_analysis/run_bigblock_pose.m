function run_bigblock_pose(photoDir,redetect)
% Recover per-frame camera poses and rectify this experiment after detection.
here=fileparts(mfilename('fullpath')); repo=fileparts(here);
if nargin<1 || isempty(photoDir), photoDir=fullfile(repo,'photo_bigblock_water'); end
if nargin<2, redetect=true; end
addpath(fullfile(repo,'water_analysis'));
run_water_pose(photoDir,redetect,here,14);
end
