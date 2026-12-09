function detect_tags(photoDir,intrFile,outDir)
% Read original distorted JPEG pixels; store raw and ideal 1-based positions.
files=dir(fullfile(photoDir,'*.jpg')); [~,order]=sort({files.name}); files=files(order);
S=load(intrFile,'intrinsics'); intr=S.intrinsics;
rows=cell(0,8);
for i=1:numel(files)
    I=im2gray(imread(fullfile(photoDir,files(i).name)));
    [ids,uv]=readAprilTag(I,'tag36h11');
    for j=1:numel(ids)
        ideal=undistortPoints(double(uv(:,:,j)),intr);
        for c=1:4
            rows(end+1,:)={files(i).name,i,ids(j),c,uv(c,1,j),uv(c,2,j),ideal(c,1),ideal(c,2)}; %#ok<AGROW>
        end
    end
    if i==1 || mod(i,8)==0
        fprintf('%s: ids %s\n',files(i).name,mat2str(ids'));
    end
end
tags=cell2table(rows,'VariableNames',{'file','frame','id','corner','u_raw','v_raw','u_ideal','v_ideal'});
writetable(tags,fullfile(outDir,'tag_corners.csv'));
save(fullfile(outDir,'tag_corners.mat'),'tags');
end
