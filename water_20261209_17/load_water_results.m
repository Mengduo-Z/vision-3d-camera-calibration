function S = load_water_results(dic)
%LOAD_WATER_RESULTS Load the 17:24 water-bottle DIC results and camera intrinsics.
% Pass a DIC result directory to inspect a different rectification.
% S.byView contains the three loaded-versus-front-unloaded comparisons.
% S.summary also includes the same-state and split-group checks.
% S.profiles and S.fields hold the column and subset measurements.
% S.poses holds the per-photo fixture poses. S.intrinsics is a cameraIntrinsics.

here = fileparts(mfilename('fullpath'));
if nargin < 1, dic = fullfile(here, 'dic'); end
opts = {'TextType', 'string', 'VariableNamingRule', 'preserve'};
S.summary = readtable(fullfile(dic, 'summary.csv'), opts{:});
S.byView = S.summary(endsWith(S.summary.comparison, "_loaded_minus_front_unloaded"), :);
S.profiles = readtable(fullfile(dic, 'profiles.csv'), opts{:});
S.fields = readtable(fullfile(dic, 'fields.csv'), opts{:});
S.poses = readtable(fullfile(here, 'pose', 'camera_poses.csv'), opts{:});
cal = load(fullfile(fileparts(here), 'calibration_20261209_1710', 'intrinsics.mat'), 'intrinsics');
S.intrinsics = cal.intrinsics;
assert(isequal(S.intrinsics.ImageSize, [6144 8192]), 'Expected the 8192 x 6144 calibration.');
end
