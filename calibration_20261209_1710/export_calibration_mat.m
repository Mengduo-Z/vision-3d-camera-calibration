function intrinsics = export_calibration_mat(jsonFile, matFile)
%EXPORT_CALIBRATION_MAT Export the checkerboard calibration for use in MATLAB.
% With no arguments, read the adjacent calibration.json and write intrinsics.mat.
% R and t map board coordinates to camera coordinates as Xcamera = R*Xboard+t.
% See origin_reference for the meaning of the board frame in each photograph.

if nargin < 1
    jsonFile = fullfile(fileparts(mfilename('fullpath')), 'calibration.json');
end
if nargin < 2
    matFile = fullfile(fileparts(jsonFile), 'intrinsics.mat');
end
c = jsondecode(fileread(jsonFile));
imageSize = double(reshape(c.image_size_wh([2 1]), 1, 2));
distortion = double(c.distortion(:).');
assert(numel(distortion) == 5, 'Expected [k1 k2 p1 p2 k3].');
% This MATLAB converter also adds one to the OpenCV principal point.
intrinsics = cameraIntrinsicsFromOpenCV(double(c.K), distortion, imageSize);

views = c.views;
output.intrinsics = intrinsics;
output.fileNames = string({views.filename}).';
output.R_board_to_camera = cat(3, views.R_board_to_camera);
output.t_board_to_camera_mm = reshape([views.t_board_to_camera_mm], 3, []).';
output.camera_center_board_mm = reshape([views.camera_center_board_mm], 3, []).';
if isfield(views, 'origin_reference')
    output.origin_reference = string({views.origin_reference}).';
end
if isfield(c, 'square_mm')
    output.square_mm = c.square_mm;
end
save(matFile, '-struct', 'output');
end
