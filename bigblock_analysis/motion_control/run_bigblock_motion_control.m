function run_bigblock_motion_control(scratch)
% Repeat the big-block DIC while holding the first unloaded pose per view.
here=fileparts(mfilename('fullpath')); work=fileparts(here); repo=fileparts(work);
if nargin < 1, scratch=tempname; end
addpath(work,fullfile(repo,'water_analysis','dic'));
run_bigblock_rectification([],scratch,true);
manifest=readtable(fullfile(scratch,'manifest.csv'),'TextType','string');
for view=unique(manifest.view).'
    i=find(manifest.view==view & manifest.state=="unloaded",1);
    assert(isequal(imread(fullfile(scratch,manifest.image(i))), ...
        imread(fullfile(work,'rectified',manifest.image(i)))), 'Fixed-pose reference differs');
end
f=run_water_dic(scratch,fullfile(work,'rectified','roi.csv'),fullfile(scratch,'results'),24);
writetable(f,fullfile(here,'fixed_pose_summary.csv'));
end
