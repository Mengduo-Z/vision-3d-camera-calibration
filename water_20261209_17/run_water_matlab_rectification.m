function checks = run_water_matlab_rectification()
%RUN_WATER_MATLAB_RECTIFICATION Rectify all 16 water JPEGs in MATLAB.
% Uses the measured-scale tag poses and fitted foam face. No rectified
% Python images are used to generate the new images.
here = fileparts(mfilename('fullpath'));
repo = fileparts(here);
poseDir = fullfile(here,'pose');
out = fullfile(here,'matlab','rectified');
if ~isfolder(out), mkdir(out); end
oldPath = path;
restore = onCleanup(@() path(oldPath));
addpath(fullfile(repo,'water_analysis'));
cal = load(fullfile(repo,'calibration_20261209_1710','intrinsics.mat'),'intrinsics');
in = cal.intrinsics;
assert(isequal(in.ImageSize,[6144,8192]),'Expected native 8K calibration.');
opts = {'TextType','string','VariableNamingRule','preserve'};
pose = readtable(fullfile(poseDir,'camera_poses.csv'),opts{:});
tags = readtable(fullfile(poseDir,'tag_map_mm.csv'),opts{:});
obs = readtable(fullfile(poseDir,'tag_corners.csv'),opts{:});
plane = jsondecode(fileread(fullfile(poseDir,'plane.json')));
assert(height(pose)==16 && numel(unique(pose.filename))==16 && ...
       isequal(sort(pose.group),repelem((1:4)',4)), 'Expected four groups of four images.');
assert(height(tags)==16 && height(obs)==256, 'Unexpected number of tag corners.');
tag2 = sortrows(tags(tags.id==2,:),'corner');
edge = norm(tag2{1,{'X','Y','Z'}}-tag2{2,{'X','Y','Z'}});
assert(abs(edge-28.7)<1e-6,'Expected the measured 28.7 mm tag map.');

% Only convert the nominal GRID layout. Pose translations and plane
% intercept already use the 28.7 mm scale. Rows increase downward.
unit = edge / 30;
pitch = 0.125 * unit;
[x,y] = meshgrid(40*unit + (0:2360)*pitch, -12*unit + (0:600)*pitch);
abc = plane.a_b_c;
world = [x(:),y(:),abc(1)*x(:)+abc(2)*y(:)+abc(3)];
grid = struct('tag_edge_mm',edge,'mm_per_pixel',pitch, ...
    'x_at_col1_mm',x(1),'y_at_row1_mm',y(1),'width_px',size(x,2), ...
    'height_px',size(x,1),'world_axes','X right, Y down; orthographic grid projected onto fitted face');
image = replace(pose.filename,'.jpg','.png');
assert(all(endsWith(image,'.png')),'Unexpected file extension.');
delta = zeros(height(pose),3);
for i=1:height(pose)
    R = reshape(pose{i,{'R11','R12','R13','R21','R22','R23','R31','R32','R33'}},3,3).';
    t = pose{i,{'tx','ty','tz'}}.';
    assert(norm(R'*R-eye(3),'fro')<1e-8 && det(R)>0,'Invalid pose.');
    % Validate the camera model separately from sampling. The MAT principal
    % point is already one-based. Convert only for this check against OpenCV.
    o = obs(obs.filename==pose.filename(i),:);
    [found,ind] = ismember(o{:,{'id','corner'}},tags{:,{'id','corner'}},'rows');
    assert(all(found) && numel(unique(ind))==16,'Tag IDs or corners do not match.');
    u0 = project_water_points(tags{ind,{'X','Y','Z'}},R,t,in)-1;
    observed = o{:,{'u_px_0','v_px_0'}};
    ref = observed + o{:,{'projected_minus_observed_u_px','projected_minus_observed_v_px'}};
    e2 = sum((u0-ref).^2,2);
    delta(i,:) = [sqrt(mean(e2)),sqrt(max(e2)),sqrt(mean(sum((u0-observed).^2,2)))];
    assert(delta(i,2)<1e-5,'MATLAB and OpenCV camera projections disagree.');

    % One backward sample per output pixel. project_water_points applies
    % the measured pose and forward lens distortion before interpolation.
    uv = project_water_points(world,R,t,in);
    source = im2gray(imread(fullfile(repo,'photo_water',pose.filename(i))));
    assert(isequal(size(source),in.ImageSize) && isa(source,'uint8'),'Unexpected image format.');
    u = reshape(single(uv(:,1)),size(x));
    v = reshape(single(uv(:,2)),size(x));
    corrected = interp2(single(source),u,v,'linear',0);
    imwrite(uint8(corrected),fullfile(out,image(i)));
    fprintf('%2d/16  %s  tag projection delta %.3g px\n',i,pose.filename(i),delta(i,2));
end
fid = fopen(fullfile(out,'grid.json'),'w');
assert(fid>=0,'Failed to open grid metadata.');
fprintf(fid,'%s\n',jsonencode(grid,'PrettyPrint',true));
fclose(fid);
manifest = table(pose.filename,pose.view,pose.state,image,pose.filename, ...
    'VariableNames',{'filename','view','state','image','pose_file'});
writetable(manifest,fullfile(out,'manifest.csv'));
checks = table(pose.filename,delta(:,1),delta(:,2),delta(:,3), ...
    'VariableNames',{'filename','projection_delta_rms_px','projection_delta_max_px','tag_fit_rms_px'});
writetable(checks,fullfile(here,'matlab','projection_check.csv'));
fprintf('MATLAB %s. All 256 tag corners checked. Max projection difference %.4g px.\n', ...
    version('-release'),max(delta(:,2)));
end
