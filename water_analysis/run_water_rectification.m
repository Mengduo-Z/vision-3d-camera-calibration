function run_water_rectification(photoDir,outDir,freeze,studyDir,bottomExtraMM)
% Project RAW JPEGs into the prior board-face reference. With freeze=true,
% keep the first same-view unloaded pose for all original frames of that view.
here=fileparts(mfilename('fullpath')); repo=fileparts(here);
if nargin<1 || isempty(photoDir), photoDir=fullfile(repo,'photo_block_water'); end
if nargin<3, freeze=false; end
if nargin<4, studyDir=here; end
if nargin<5, bottomExtraMM=0; end
if nargin<2 || isempty(outDir)
    if freeze, outDir=fullfile(studyDir,'frozen'); else, outDir=fullfile(studyDir,'rectified'); end
end
if ~isfolder(outDir), mkdir(outDir); end
cal=load(fullfile(repo,'calibration_MF052_results','intrinsics.mat'),'intrinsics');
plane=jsondecode(fileread(fullfile(here,'reference','plane.json')));
poses=readtable(fullfile(studyDir,'pose','camera_poses.csv'),'TextType','string');
spacing=plane.mm_per_pixel; padX=round(8/spacing); padY=round(12/spacing);
x=plane.x_at_col1_mm+(-padX:plane.grid_size_hw(2)-1+padX)*spacing;
y=plane.y_at_row1_mm+(-padY:plane.grid_size_hw(1)-1+padY+round(bottomExtraMM/spacing))*spacing;
[xg,yg]=meshgrid(x,y); grid=plane.world_origin_mm(:).'+ ...
    xg(:).*plane.axis_x(:).'+yg(:).*plane.axis_down(:).';
m=struct('mm_per_pixel',spacing,'x_at_col1_mm',x(1),'y_at_row1_mm',y(1),...
    'width_px',numel(x),'height_px',numel(y));
writetable(struct2table(m),fullfile(outDir,'grid.csv'));
fid=fopen(fullfile(outDir,'grid.json'),'w');fprintf(fid,'%s',jsonencode(m,'PrettyPrint',true));fclose(fid);
image=strings(height(poses),1); pose_file=image;
for k=1:height(poses)
    idx=k;
    if freeze
        idx=find(poses.view==poses.view(k) & poses.state=="unloaded",1,'first');
    end
    pose_file(k)=poses.file(idx);
    R=reshape(poses{idx,{'R11','R12','R13','R21','R22','R23','R31','R32','R33'}},3,3).';
    t=poses{idx,{'tx','ty','tz'}}.';
    source=im2gray(imread(fullfile(photoDir,poses.file(k)))); sample=project_water_points(grid,R,t,cal.intrinsics);
    I=interp2(single(source),single(reshape(sample(:,1),size(xg))), ...
        single(reshape(sample(:,2),size(xg))),'linear',0);
    image(k)=erase(poses.file(k),".jpg")+".png";
    imwrite(uint8(I),fullfile(outDir,image(k)));
end
manifest=table(poses.file,poses.view,poses.state,image,pose_file,...
    'VariableNames',{'filename','view','state','image','pose_file'});
writetable(manifest,fullfile(outDir,'manifest.csv'));
end
