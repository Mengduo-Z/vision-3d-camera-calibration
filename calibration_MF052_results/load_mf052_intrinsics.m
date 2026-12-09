function intrinsics = load_mf052_intrinsics(jsonFile, matFile)
%LOAD_MF052_INTRINSICS Import calibrated JPEG intrinsics for AprilTag or DIC.
% intrinsics = load_mf052_intrinsics() reads the adjacent calibration.json.
% load_mf052_intrinsics("calibration.json","intrinsics.mat") saves intrinsics
% and, when available, the file names and per-view checkerboard poses.

if nargin < 1
    jsonFile = fullfile(fileparts(mfilename('fullpath')), 'calibration.json');
end
calibration = jsondecode(fileread(jsonFile));
imageSize = double(calibration.image_size_wh([2, 1]));
distortion = double(calibration.distortion(:).');
assert(numel(distortion) == 5, 'Expected [k1 k2 p1 p2 k3].');
% This converter shifts the OpenCV principal point to MATLAB's 1-based
% pixel centers and groups the radial and tangential coefficients.
intrinsics = cameraIntrinsicsFromOpenCV(double(calibration.K), ...
    distortion, imageSize(:).');

if nargin >= 2 && strlength(matFile) > 0
    output = struct('intrinsics', intrinsics);
    if isfield(calibration, 'views') && ~isempty(calibration.views)
        views = calibration.views;
        output.fileNames = string({views.filename}).';
        output.R_board_to_camera = cat(3, views.R_board_to_camera);
        output.t_board_to_camera_mm = reshape([views.t_board_to_camera_mm], 3, []).';
        output.camera_center_board_mm = reshape([views.camera_center_board_mm], 3, []).';
    end
    save(matFile, '-struct', 'output');
end
end
