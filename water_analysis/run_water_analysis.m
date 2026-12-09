function comparison = run_water_analysis
% From the repository root: addpath('water_analysis'); T = run_water_analysis;
here = fileparts(mfilename('fullpath'));
addpath(here,fullfile(here,'dic'));
run_water_pose; % detect camera poses and rectify all 58 images
current = run_water_dic; % uses the measured no-load ROI for each view
prior = readtable(fullfile(here,'reference','metal_only_summary.csv'),'TextType','string');
mass = readtable(fullfile(here,'reference','load_masses.csv'),'TextType','string');
metal = mass.measured_g(mass.component == "metal");
bottle = mass.measured_g(mass.component == "filled_bottle_including_container");
assert(isscalar(metal) && isscalar(bottle) && metal>0 && bottle>0);
current = sortrows(current(current.comparison=="loaded_minus_unloaded",:),'view');
prior = sortrows(prior(prior.comparison=="loaded_minus_unloaded",:),'view');
assert(isequal(current.view,prior.view));
NperGram = 9.80665 / 1000;
comparison = table(current.view,repmat(metal*NperGram,height(current),1), ...
    repmat((metal+bottle)*NperGram,height(current),1), ...
    prior.center_bend_mm,current.center_bend_mm,current.center_bend_mm-prior.center_bend_mm, ...
    'VariableNames',{'view','metal_force_N','combined_force_N','metal_bend_mm','combined_bend_mm','added_bend_mm'});
disp(comparison);
end
