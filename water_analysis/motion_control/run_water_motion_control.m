function run_water_motion_control(scratch)
% Keep each view at its first no-load pose to measure the effect of turning
% off frame-by-frame motion compensation. Metric scale and DIC stay fixed.
here=fileparts(mfilename('fullpath')); work=fileparts(here);
if nargin < 1, scratch=tempname; end
addpath(work,fullfile(work,'dic'));
run_water_rectification([],scratch,true);
manifest=readtable(fullfile(scratch,'manifest.csv'),'TextType','string');
for v=unique(manifest.view).'
    i=find(manifest.view==v & manifest.state=="unloaded",1);
    assert(isequal(imread(fullfile(scratch,manifest.image(i))), ...
        imread(fullfile(work,'rectified',manifest.image(i)))), ...
        'The two reference images should be identical.');
end
f=run_water_dic(scratch,fullfile(work,'rectified','roi.csv'),fullfile(scratch,'results'));
writetable(f,fullfile(here,'fixed_pose_summary.csv'));
end
