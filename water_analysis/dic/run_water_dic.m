function summary = run_water_dic(rectDir, roiFile, outDir, coarseRadiusMM)
%RUN_WATER_DIC Subset DIC on rectified images of the water loading experiment.
% manifest.csv: filename,view,state,image (PNG path relative to rectDir).
% roi.csv: view,mm_per_px,tlx,tly,trx,try,brx,bry,blx,bly (1-based pixels).
% Give the four corners of the visible speckled face in the unloaded image.
% v/down is positive; corrected v is relative to two end bands on the face.
% Optional coarseRadiusMM expands the search for correspondences when camera
% motion is large. It never warps an image or subtracts a measured shift.

here = fileparts(mfilename('fullpath'));
if nargin < 1, rectDir = fullfile(here,'..','rectified'); end
if nargin < 2, roiFile = fullfile(rectDir,'roi.csv'); end
if nargin < 3, outDir = fullfile(here,'results'); end
if nargin < 4, coarseRadiusMM = 18; end
if ~isfolder(outDir), mkdir(outDir); end
meta = readtable(fullfile(rectDir,'manifest.csv'),'TextType','string','VariableNamingRule','preserve');
roi = readtable(roiFile,'TextType','string','VariableNamingRule','preserve');
views = unique(meta.view,'stable');
fields = table(); profiles = table(); summary = table();
for iv = 1:numel(views)
    name = views(iv);
    limits = roi(roi.view==name,:);
    assert(height(limits)==1, 'Expected one ROI for %s.',name);
    scale = limits.mm_per_px;
    images = sortrows(meta(meta.view==name,:),'filename');
    [ua,ub,u] = stateMeans(images(images.state=="unloaded",:),rectDir);
    [la,lb,l] = stateMeans(images(images.state=="loaded",:),rectDir);
    rd = max(6,round(3.2/scale));
    search = max(7,round(5.5/scale));
    [grid,rd] = faceGrid(limits,rd,scale);
    names = ["loaded_minus_unloaded","unloaded_repeat","loaded_repeat","early_means","late_means"];
    refs = {u,ua,la,ua,ub};
    tgts = {l,ub,lb,la,lb};
    loadedGrid = grid;
    for k=1:numel(names)
        % Controls compare disjoint chronological halves of a single state.
        evalGrid = grid;
        if names(k) == "loaded_repeat"
            evalGrid = loadedGrid;
        end
        seed = zeros(size(evalGrid,1),2);
        if coarseRadiusMM > 0
            seed = broadSearchSeed(refs{k},tgts{k},evalGrid,rd,search,ceil(coarseRadiusMM/scale));
        end
        [nodes,profile,row] = compareGrids(refs{k},tgts{k},evalGrid,rd,search,scale,seed);
        if names(k) == "loaded_minus_unloaded"
            % In the loaded-state repeat control, measure the same material
            % patches on the displaced face. At midspan its motion exceeds
            % the patch height. Preserve original material position labels.
            good = nodes.accepted;
            loadedGrid(good,2:3) = round(grid(good,2:3)+[nodes.u_px(good),nodes.v_px(good)]);
        end
        nodes.view(:) = name; nodes.comparison(:) = names(k);
        profile.view(:) = name; profile.comparison(:) = names(k);
        row.view = name; row.comparison = names(k);
        row.subset_side_px = 2*rd+1;
        row.search_radius_px = search;
        if coarseRadiusMM > 0
            row.median_search_seed_u_px = median(seed(:,1));
            row.median_search_seed_v_px = median(seed(:,2));
        end
        row.unloaded_frames = nnz(images.state=="unloaded");
        row.loaded_frames = nnz(images.state=="loaded");
        fields = [fields; nodes]; %#ok<AGROW>
        profiles = [profiles; profile]; %#ok<AGROW>
        summary = [summary; row]; %#ok<AGROW>
        fprintf('%s %s: %d / %d valid, center bend %.4f mm, median NCC %.4f\n',...
            name,names(k),row.accepted,row.total,row.center_bend_mm,row.median_zncc);
    end
end
writetable(fields,fullfile(outDir,'dic_fields.csv'));
writetable(profiles,fullfile(outDir,'dic_profiles.csv'));
writetable(summary,fullfile(outDir,'dic_summary.csv'));
save(fullfile(outDir,'dic_results.mat'),'fields','profiles','summary','roi','meta');
makeFigures(profiles,fields,views,outDir);
end

function [early,late,overall] = stateMeans(rows,rectDir)
n = height(rows);
assert(n>=2,'Two or more repeat frames are required in each state.');
m = floor(n/2);
for k=1:n
    a = imread(fullfile(rectDir,rows.image(k)));
    if ndims(a)>2, a = im2gray(a); end
    a = im2single(a);
    if k==1, early = zeros(size(a),'single'); late = early; end
    if k<=m, early = early+a; else, late = late+a; end
end
overall = (early+late)/n; early = early/m; late = late/(n-m);
end

function [grid,r] = faceGrid(roi,r,scale)
% x spans the common footprint of top and bottom face edges.
xl = max(roi.tlx,roi.blx); xr = min(roi.trx,roi.brx);
gt = @(x) interp1([roi.tlx,roi.trx],[roi.tly,roi.('try')],x,'linear','extrap');
gb = @(x) interp1([roi.blx,roi.brx],[roi.bly,roi.bry],x,'linear','extrap');
xs = [xl,xr];
r = min(r,max(6,floor(min(gb(xs)-gt(xs))/3.2)));
step = max(5,round(3/scale));
xx = round(linspace(xl+r+3,xr-r-3,max(12,1+floor((xr-xl-2*r-6)/step))));
assert(all(gb(xx)-gt(xx)>2*r+2),'Too little visible speckle depth inside ROI');
% Leave enough space for each square patch even on a slightly sloping edge.
margin = r*(1+max(abs([gt(xr)-gt(xl),gb(xr)-gb(xl)]))/(xr-xl))+1;
grid = zeros(numel(xx)*3,5);
for i=1:numel(xx)
    y = round(linspace(gt(xx(i))+margin,gb(xx(i))-margin,3));
    assert(y(1)<=y(end),'Speckled face is too narrow for these patches');
    grid((i-1)*3+(1:3),:) = [repmat(i,3,1),repmat(xx(i),3,1),y(:),...
        repmat((xx(i)-xl)/(xr-xl),3,1), (y(:)-gt(xx(i)))/(gb(xx(i))-gt(xx(i)))];
end
end

function seed = broadSearchSeed(a,b,g,r,search,radius)
% Track dispersed speckles with the same NCC detector in a broader window
% to locate the narrow search box. 'peak' always returns x_target - x_ref.
idx = 2:3:size(g,1);
idx = idx(round(linspace(1,numel(idx),17)));
offsets = nan(numel(idx),2);
for k=1:numel(idx)
    i=idx(k);
    [u,v,z,gap,tex] = peak(a,b,g(i,2),g(i,3),r,0,0,radius);
    if isfinite(u) && z>=.75 && gap>=.015 && tex>=.025
        offsets(k,:)=[u,v];
    end
end
ok=all(isfinite(offsets),2);
assert(nnz(ok)>=4,'Too few clear matches in coarse search.');
% Predict the location of each fine search window from valid coarse nodes
% along the face. The midspan and the end bands can move very differently.
xp=g(idx(ok),2);
offsets=offsets(ok,:);
if max(abs(offsets),[],'all')<=0.8*search
    seed=zeros(size(g,1),2);
else
    smoothed=movmedian(offsets,3,1);
    queryX=max(min(g(:,2),max(xp)),min(xp));
    seed=round(interp1(xp,smoothed,queryX,'linear'));
end
end

function [nodes,p,s] = compareGrids(a,b,g,r,search,scale,seed)
n = size(g,1); d = nan(n,2); zn = nan(n,1); margin = zn; closure = zn; tex = zn;
for i=1:n
    x = g(i,2); y = g(i,3);
    [u,v,z,sp,texture] = peak(a,b,x,y,r,seed(i,1),seed(i,2),search);
    zn(i)=z; margin(i)=sp; tex(i)=texture; d(i,:)=[u,v];
    if isfinite(u) && z>=.75 && sp>=.015 && texture>=.025
        [bu,bv] = peak(b,a,x+round(u),y+round(v),r,-round(u),-round(v),min(search,12));
        closure(i) = hypot(u+bu,v+bv);
    end
end
ok = isfinite(closure) & closure<=.75 & zn>=.75 & margin>=.015 & tex>=.025;
nodes = array2table([g,d,scale*d,zn,margin,closure,tex], 'VariableNames',...
    {'column_index','x_px','y_px','length_fraction','depth_fraction','u_px','v_px',...
     'u_mm','v_mm','zncc','peak_margin','fb_closure_px','reference_sd'});
nodes.accepted = ok;
nodes.view = strings(n,1); nodes.comparison = strings(n,1);
cols = unique(g(:,1)); nx = numel(cols);
p = array2table(nan(nx,7),'VariableNames',{'length_fraction','x_px','u_mm','v_mm','bend_mm','valid_rows','median_zncc'});
for i=1:nx
    in = g(:,1)==cols(i); q = in & ok;
    p.length_fraction(i) = median(g(in,4));
    p.x_px(i) = median(g(in,2)); p.valid_rows(i) = nnz(q);
    if nnz(q)>=2
        p.u_mm(i) = median(nodes.u_mm(q)); p.v_mm(i) = median(nodes.v_mm(q));
        p.median_zncc(i) = median(zn(q));
    end
end
p.view = strings(nx,1); p.comparison = strings(nx,1);
xl = p.length_fraction>=.05 & p.length_fraction<=.15 & isfinite(p.v_mm);
xr = p.length_fraction>=.85 & p.length_fraction<=.95 & isfinite(p.v_mm);
nL=nnz(xl); nR=nnz(xr);
baseline = nan(n,1);
if nL>=2 && nR>=2
    anchorX = [median(p.length_fraction(xl)),median(p.length_fraction(xr))];
    anchorV = [median(p.v_mm(xl)),median(p.v_mm(xr))];
    p.bend_mm = p.v_mm-interp1(anchorX,anchorV,p.length_fraction,'linear','extrap');
    baseline = interp1(anchorX,anchorV,g(:,4),'linear','extrap');
end
nodes.bend_mm = nodes.v_mm-baseline; nodes.bend_mm(~ok)=NaN;
% Small apparent axial strain from a 20 mm virtual gauge on each depth
% track. Fit u against reference x; keep only gauges with >= 15 mm span.
track = repmat((1:3)',nx,1);
nodes.depth_track = track;
nodes.eps_xx = nan(n,1); nodes.gauge_span_mm = nan(n,1);
for i=find(ok)'
    dx=(g(:,2)-g(i,2))*scale;
    q=ok & track==track(i) & abs(dx)<=10;
    span=range(dx(q));
    if nnz(q)>=5 && span>=15 && any(dx(q)<0) && any(dx(q)>0)
        line=polyfit(dx(q),nodes.u_mm(q),1); nodes.eps_xx(i)=line(1); nodes.gauge_span_mm(i)=span;
    end
end
center = p.length_fraction>=.45 & p.length_fraction<=.55;
interior = p.length_fraction>=.15 & p.length_fraction<=.85;
s = table(n,nnz(ok),nL,nR,median(zn(ok),'omitnan'),median(p.u_mm(center),'omitnan'),...
    median(p.v_mm(center),'omitnan'),median(p.bend_mm(center),'omitnan'),...
    prctile(abs(p.bend_mm(interior)),95),sqrt(mean(p.bend_mm(interior).^2,'omitnan')),...
    median(closure(ok),'omitnan'), 'VariableNames',{'total','accepted','left_anchor_cols','right_anchor_cols',...
    'median_zncc','center_u_mm','center_v_mm','center_bend_mm','interior_abs_bend_p95_mm',...
    'interior_bend_rms_mm','median_fb_px'});
for j=1:3
    c=track==j & g(:,4)>=.45 & g(:,4)<=.55;
    s.("center_eps_track"+j)=median(nodes.eps_xx(c),'omitnan');
end
s.abs_eps_p95=prctile(abs(nodes.eps_xx(ok & g(:,4)>=.15 & g(:,4)<=.85)),95);
end

function [du,dv,z,gap,contrast] = peak(a,b,x,y,r,dx,dy,s)
% Search only full-overlap NCC candidates; subpixel location uses 2-D Hessian.
du=NaN; dv=NaN; z=NaN; gap=NaN; contrast=NaN;
[h,w] = size(a);
if x-r<1 || x+r>w || y-r<1 || y+r>h, return; end
t = a(y-r:y+r,x-r:x+r);
contrast = std(t(:)); if contrast<.025, return; end
x0 = max(r+1,x+dx-s); x1 = min(w-r,x+dx+s);
y0 = max(r+1,y+dy-s); y1 = min(h-r,y+dy+s);
if min(x1-x0,y1-y0)<3, return; end
region = b(y0-r:y1+r,x0-r:x1+r);
c = normxcorr2(t,region);
c = c(2*r+1:end-2*r,2*r+1:end-2*r);
[z,ind] = max(c,[],'all'); [iy,ix] = ind2sub(size(c),ind);
if ix==1 || ix==size(c,2) || iy==1 || iy==size(c,1), return; end
q = double(c(iy-1:iy+1,ix-1:ix+1));
grad = [(q(2,3)-q(2,1))/2;(q(3,2)-q(1,2))/2];
xy = (q(3,3)-q(3,1)-q(1,3)+q(1,1))/4;
H = [q(2,1)-2*q(2,2)+q(2,3),xy;xy,q(1,2)-2*q(2,2)+q(3,2)];
if H(1,1)>=0 || det(H)<=1e-10, return; end
offs = -H\grad;
if max(abs(offs))>1, return; end
du = x0+ix-1+offs(1)-x; dv = y0+iy-1+offs(2)-y;
% Peak separation is evaluated outside a +/-4 px neighbourhood.
c(max(1,iy-4):min(end,iy+4),max(1,ix-4):min(end,ix+4)) = -Inf;
gap=z-max(c,[],'all');
end

function makeFigures(p,f,views,outDir)
fig=figure('Visible','off','Color','white','Position',[40 40 1040 820]);
ax=gobjects(numel(views),1); tl=tiledlayout(fig,numel(views),1,'TileSpacing','compact','Padding','compact');
for i=1:numel(views)
    ax(i)=nexttile(tl); hold on;
    for comp=["loaded_minus_unloaded","unloaded_repeat","loaded_repeat"]
        rows=p(p.view==views(i)&p.comparison==comp,:);
        if comp=="loaded_minus_unloaded"
            plot(100*rows.length_fraction,rows.bend_mm,'-','Color',[.03,.30,.55],'LineWidth',2,'DisplayName','Loaded - unloaded');
        elseif comp=="unloaded_repeat"
            plot(100*rows.length_fraction,rows.bend_mm,'--','Color',[.7,.34,.06],'LineWidth',1.25,'DisplayName','Unloaded split');
        else
            plot(100*rows.length_fraction,rows.bend_mm,':','Color',[.28,.49,.33],'LineWidth',1.4,'DisplayName','Loaded split');
        end
    end
    yline(0,'Color',[.3 .3 .3],'HandleVisibility','off'); grid on;
    xlim([0 100]); ylabel('Bend (mm)'); title(views(i),'Interpreter','none');
    set(gca,'YDir','reverse'); if i==1, legend('Location','bestoutside'); end
end
linkaxes(ax,'xy'); xlabel(ax(end),'Position along observed face (%)');
title(tl,'Long-edge bending relative to the two end bands (positive downward)');
exportgraphics(fig,fullfile(outDir,'bending_profiles.png'),'Resolution',170); close(fig);
fig=figure('Visible','off','Color','white','Position',[40 40 1040 730]);
tl=tiledlayout(fig,numel(views),1,'TileSpacing','compact','Padding','compact');
keep=f.comparison=="loaded_minus_unloaded" & f.accepted & isfinite(f.bend_mm);
lim = max(.01,prctile(abs(f.bend_mm(keep)),99));
for i=1:numel(views)
    nexttile(tl); hold on; in=f.view==views(i)&f.comparison=="loaded_minus_unloaded";
    q=keep&in; scatter(100*f.length_fraction(q),100*f.depth_fraction(q),40,f.bend_mm(q),'filled');
    q=in&~keep; scatter(100*f.length_fraction(q),100*f.depth_fraction(q),12,[.4 .4 .4],'x');
    set(gca,'YDir','reverse'); xlim([0 100]); ylim([0 100]); grid on;
    clim([-lim lim]); cb=colorbar; cb.Label.String='Bend (mm)';
    ylabel('Depth (%)'); title(views(i),'Interpreter','none');
end
xlabel('Position along observed face (%)'); title(tl,'Local DIC samples on the speckled side face');
exportgraphics(fig,fullfile(outDir,'displacement_field.png'),'Resolution',170); close(fig);
end
