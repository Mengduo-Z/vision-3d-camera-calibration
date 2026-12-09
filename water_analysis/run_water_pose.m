function run_water_pose(photoDir, redetect)
% Estimate 58 individual poses in the original fixture frame and sample its
% speckled face. Run with the water_analysis folder on the MATLAB path.
% Requires Computer Vision, Optimization and Image Processing Toolboxes.
out=fileparts(mfilename('fullpath')); repo=fileparts(out);
if nargin<1 || isempty(photoDir), photoDir=fullfile(repo,'photo_block_water'); end
if nargin<2, redetect=true; end
calFile=fullfile(repo,'calibration_MF052_results','intrinsics.mat');
camera=load(calFile,'intrinsics'); in=camera.intrinsics;
poseOut=fullfile(out,'pose'); rect=fullfile(out,'rectified');
if ~isfolder(poseOut), mkdir(poseOut); end
if ~isfolder(rect), mkdir(rect); end
if redetect, detect_tags(photoDir,calFile,poseOut); end
tags=readtable(fullfile(poseOut,'tag_corners.csv'),'TextType','string');
marks=readtable(fullfile(out,'reference','tag_map_mm.csv'));
files=unique(tags.file,'stable'); n=numel(files); assert(n==58,'Expected 58 filenames.');
rs=zeros(n,9); ts=zeros(n,3); centers=ts; E=zeros(n,4); rms=zeros(n,1);
Rall=zeros(3,3,n); residuals=zeros(16,2,n);
view=strings(n,1); state=view; group=zeros(n,1);
ids=[2,4,6,0]; world=zeros(16,3);
for j=1:4
    tag=sortrows(marks(marks.id==ids(j),:),'corner');
    world(4*j-3:4*j,:)=[tag.X,tag.Y,tag.Z];
end
op=optimoptions('lsqnonlin','Display','off','MaxIterations',100, ...
    'FunctionTolerance',1e-10,'StepTolerance',1e-11);
for k=1:n
    [view(k),state(k),group(k)]=captureGroup(files(k));
    uv=zeros(16,2); uvIdeal=uv;
    for j=1:4
        h=sortrows(tags(tags.file==files(k) & tags.id==ids(j),:),'corner');
        assert(height(h)==4,'Missing or ambiguous upright marker %d in %s.',ids(j),files(k));
        ix=4*j-3:4*j; uv(ix,:)=[h.u_raw,h.v_raw]; uvIdeal(ix,:)=[h.u_ideal,h.v_ideal];
    end
    % The first four corners are on the ID 2 reference plane, Z=0.
    initial=initPlane(world(1:4,:),uvIdeal(1:4,:),in);
    z=lsqnonlin(@(b)reproj(b,world,in,uv),initial,[],[],op);
    R=rotvec2mat3d(z(1:3).'); t=z(4:6); assert(all(world*R(3,:)'+t(3)>0));
    Rall(:,:,k)=R; rs(k,:)=reshape(R.',1,9); ts(k,:)=t.'; centers(k,:)=(-R.'*t).';
    e=project_water_points(world,R,t,in)-uv; residuals(:,:,k)=e;
    e2=sum(e.^2,2); E(k,:)=sqrt(mean(reshape(e2,4,4),1)); rms(k)=sqrt(mean(e2));
end
names={'R11','R12','R13','R21','R22','R23','R31','R32','R33','tx','ty','tz', ...
    'Cx','Cy','Cz','reproj_rms_px','tag2_rms_px','tag4_rms_px','tag6_rms_px','tag0_rms_px'};
poses=[table(files,view,state,group,'VariableNames',{'file','view','state','group'}), ...
    array2table([rs,ts,centers,rms,E],'VariableNames',names)];
writetable(poses,fullfile(poseOut,'camera_poses.csv'));
run_water_rectification(photoDir,rect,false);
groups=table();
for g=1:6
    ix=group==g; a=find(ix,1); [U,~,V]=svd(mean(Rall(:,:,ix),3));
    R=U*diag([1,1,det(U*V.')])*V.'; center=mean(centers(ix,:),1);
    axis=R(3,:); yaw=atan2d(axis(1),axis(3)); pitch=asind(axis(2));
    groups=[groups;table(g,view(a),state(a),nnz(ix),center(1),center(2),center(3), ...
        yaw,pitch,sqrt(mean(rms(ix).^2)),min(rms(ix)),max(rms(ix)),...
        'VariableNames',{'group','view','state','n','Cx_mm','Cy_mm','Cz_mm',...
        'yaw_right_deg','tilt_down_deg','rms_px','min_rms_px','max_rms_px'})]; %#ok<AGROW>
end
disp(groups); writetable(groups,fullfile(poseOut,'group_poses.csv'));
metric=zeros(3,2); viewNames=["left";"front";"right"];
for k=1:3
    v=view==viewNames(k);
    d=median(residuals(:,:,v & state=="loaded"),3)-median(residuals(:,:,v & state=="unloaded"),3);
    normD=vecnorm(d,2,2); metric(k,:)=[sqrt(mean(normD.^2)),max(normD)];
end
check=[table(viewNames,'VariableNames',{'view'}),array2table(metric,...
    'VariableNames',{'load_change_residual_rms_px','load_change_residual_max_px'})];
writetable(check,fullfile(poseOut,'relative_pose_check.csv'));
showTags(photoDir,tags,files,group,view,state,ids,poseOut);
end

function [name,state,g]=captureGroup(file)
tm=str2double(extractBetween(file,14,19));
ranges=[154048 154051;154211 154214;154500 154502;154607 154611;154638 154640;154823 154824];
g=find(tm>=ranges(:,1)&tm<=ranges(:,2)); assert(isscalar(g));
vs=["left","left","front","front","right","right"];
ss=["loaded","unloaded","unloaded","loaded","loaded","unloaded"];
name=vs(g); state=ss(g);
end

function z=initPlane(p,uv,in)
uv=(uv-in.PrincipalPoint)./in.FocalLength; A=zeros(8,9);
for i=1:4
    q=[p(i,1:2),1]; A(2*i-1,:)=[q,0,0,0,-uv(i,1)*q]; A(2*i,:)=[0,0,0,q,-uv(i,2)*q];
end
[~,~,V]=svd(A); H=reshape(V(:,end),3,3)'; H=H*sign(H(3,3));
H=H*2/(norm(H(:,1))+norm(H(:,2))); [U,~,V]=svd([H(:,1),H(:,2),cross(H(:,1),H(:,2))]);
R=U*diag([1,1,det(U*V.')])*V.'; z=[rotmat2vec3d(R)';H(:,3)];
end

function e=reproj(z,p,in,uv)
e=project_water_points(p,rotvec2mat3d(z(1:3).'),z(4:6),in)-uv; e=e(:);
end

function showTags(photos,tags,files,group,view,state,used,out)
f=figure('Visible','off','Color','white','Position',[50 50 1200 1000]);
tl=tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for g=1:6
    n=find(group==g,1); nexttile(tl);
    imshow(imresize(imread(fullfile(photos,files(n))),.25)); hold on
    t=tags(tags.file==files(n),:);
    for id=unique(t.id).'
        q=t(t.id==id,:); x=(q.u_raw-.5)*.25+.5; y=(q.v_raw-.5)*.25+.5;
        if ismember(id,used), c=[.1,.95,.55]; else, c=[1,.72,.18]; end
        plot(x([1:end,1]),y([1:end,1]),'Color',c,'LineWidth',1.5);
        text(mean(x),min(y)-6,num2str(id),'Color',c,'BackgroundColor','black','FontSize',7);
    end
    title(view(n)+" / "+state(n)+"  "+files(n),'Interpreter','none');
end
title(tl,'Water series: upright pose markers in green, other detections in amber');
exportgraphics(f,fullfile(out,'tag_detection.png'),'Resolution',110); close(f);
end
