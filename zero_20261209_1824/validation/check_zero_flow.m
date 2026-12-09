function T = check_zero_flow()
% Independently track the DIC sample centres by pyramidal Lucas-Kanade flow.
% Uses MATLAB Computer Vision Toolbox and the zero test's rectified images.
here = fileparts(mfilename('fullpath'));
runDir = fileparts(here);
rect = fullfile(runDir, 'rectified');
manifest = readtable(fullfile(rect, 'manifest.csv'), 'TextType', 'string');
fields = readtable(fullfile(runDir, 'dic', 'group_fields.csv'), 'TextType', 'string');
grid = jsondecode(fileread(fullfile(rect,'grid.json')));
scale = grid.mm_per_pixel;
front = sortrows(manifest(manifest.group==1,:), 'filename');
reference = meanFrame(rect,front.image);
summaries = cell(7,1);
for g = 1:7
    member = sortrows(manifest(manifest.group==g,:), 'filename');
    a = reference;
    if g == 1
        a = meanFrame(rect,front.image(1:2));
        b = meanFrame(rect,front.image(3:4));
    else
        b = meanFrame(rect,member.image);
    end
    data = sortrows(fields(fields.group==g,:), 'node');
    xy = double([data.x_px,data.y_px]) + 1;
    [tracked,good] = track(a,b,xy,3);
    shift = (double(tracked) - xy)*scale;
    good = good & patchCorrelation(a,b,xy,tracked,8)>=0.75;
    initialCount = nnz(good);
    initialRms = sqrt(mean(sum(shift(good,:).^2,2)));
    % A short patch can settle on a similar-looking dot at a coarser scale.
    % Require the same track at a second pyramid depth, plus surrounding texture.
    [fine,validFine] = track(a,b,xy,1);
    good = good & validFine & vecnorm(double(fine)-double(tracked),2,2)<=0.75 ...
                & patchCorrelation(a,b,xy,tracked,15)>=0.75;
    both = good & isfinite(data.u_mm) & isfinite(data.v_mm);
    du = data.u_mm(both)-shift(both,1);
    dv = data.v_mm(both)-shift(both,2);
    flowRMS = sqrt(mean(sum(shift(both,:).^2,2)));
    dicRMS = sqrt(mean(data.u_mm(both).^2+data.v_mm(both).^2));
    diffRMS = sqrt(mean(du.^2+dv.^2));
    summaries{g} = table(g,member.view(1),height(data),initialCount,initialRms,nnz(good),nnz(both), ...
        dicRMS,flowRMS,diffRMS, 'VariableNames',{'group','view','n_nodes','single_scale_valid', ...
        'single_scale_vector_rms_mm','flow_valid', ...
        'common_valid','dic_vector_rms_mm','flow_vector_rms_mm','method_difference_rms_mm'});
end
T = vertcat(summaries{:});
writetable(T,fullfile(here,'matlab_flow.csv'));
end

function frame = meanFrame(root, names)
% Match numpy.rint on half-integer group means.
x = double(imread(fullfile(root,names(1))));
for i = 2:numel(names)
    x = x + double(imread(fullfile(root,names(i))));
end
m = x / numel(names);
base = floor(m);
frame = uint8(base + double(m-base > .5 | (m-base == .5 & mod(base,2)==1)));
end

function [points,valid] = track(a,b,xy,levels)
tracker = vision.PointTracker('NumPyramidLevels',levels,'BlockSize',[31 31], ...
                             'MaxBidirectionalError',0.75,'MaxIterations',50);
initialize(tracker,xy,a);
[points,valid] = step(tracker,b);
release(tracker);
end

function rho = patchCorrelation(a,b,xy,tracked,radius)
[dx,dy] = meshgrid(-radius:radius);
ref = griddedInterpolant(single(a),'linear','none');
mov = griddedInterpolant(single(b),'linear','none');
s = double(ref(xy(:,2)+dy(:).',xy(:,1)+dx(:).'));
t = double(mov(double(tracked(:,2))+dy(:).',double(tracked(:,1))+dx(:).'));
s = s - mean(s,2);
t = t - mean(t,2);
rho = sum(s.*t,2) ./ sqrt(sum(s.^2,2).*sum(t.^2,2));
end
