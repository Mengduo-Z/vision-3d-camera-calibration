function summary = run_bigblock_analysis(photoDir, redetect)
% Recompute pose-corrected DIC for the 2526 g experiment from the JPEGs.
% Pass false as the second argument to reuse the archived AprilTag corners.
here = fileparts(mfilename('fullpath'));
repo = fileparts(here);
if nargin < 1, photoDir = []; end
if nargin < 2, redetect = true; end
addpath(fullfile(repo,'water_analysis','dic'));
run_bigblock_pose(photoDir,redetect);
rectified = fullfile(here,'rectified');
allResults = run_water_dic(rectified,fullfile(rectified,'roi.csv'), ...
    fullfile(here,'dic','results'),24);
summary = allResults(allResults.comparison == "loaded_minus_unloaded",:);
disp(summary(:,{'view','accepted','total','center_v_mm','center_bend_mm', ...
    'center_eps_track1','center_eps_track2','center_eps_track3'}));
end
