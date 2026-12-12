function S = run_water_matlab(pythonExe)
%RUN_WATER_MATLAB Rectify the bottle experiment and compare against OpenCV.
%   S = run_water_matlab() uses "python" from PATH.
%   S = run_water_matlab("C:\path\to\python.exe") selects the interpreter.
%   Run run_water_matlab_rectification alone for MATLAB-only rectification.
if nargin==0, pythonExe = 'python'; end
here = fileparts(mfilename('fullpath'));
out = fullfile(here,'matlab');
projection = run_water_matlab_rectification();
% Keep the DIC estimator identical in both branches. The child process
% reads this run's MATLAB images, never replacing the original DIC outputs.
cmd = sprintf('"%s" -B "%s"',pythonExe,fullfile(here,'compare_matlab.py'));
[status,msg] = system(cmd);
if status ~= 0, error('Water:DIC','Comparison failed after rectification:\n%s',msg); end
S = load_water_results(fullfile(out,'dic'));
S.projection = projection;
opts = {'TextType','string','VariableNamingRule','preserve'};
S.imageComparison = readtable(fullfile(out,'image_comparison.csv'),opts{:});
S.comparison = readtable(fullfile(out,'comparison.csv'),opts{:});
S.byViewComparison = S.comparison(endsWith(S.comparison.comparison,"_loaded_minus_front_unloaded"),:);
assert(height(S.byViewComparison)==3,'Missing loaded views.');
disp(S.byViewComparison(:,{'comparison','common_n','python_center_bend_mm', ...
    'matlab_center_bend_mm','delta_center_bend_mm','profile_rmse_mm'}));
chart = fullfile(out,'rectification_comparison.png');
fprintf('Comparison figure: %s\n',chart);
if usejava('desktop') && nargout==0
    figure('Name','Water load | MATLAB and OpenCV rectification','NumberTitle','off');
    image(imread(chart));
    axis image off
end
end
