function run_all(close_figures)
%RUN_ALL  Runs every tutorial step (each in its own workspace) and reports OK/FAIL.
%   All figures stay open (and are saved as PNG in matlab/figures/tutorial/<step>/); run_all(true) closes them
%   after each step.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 1, close_figures = false; end
here = fileparts(mfilename('fullpath'));
files = dir(fullfile(here, 'step*.m'));
for k = 1:numel(files)
    t = tic;
    try
        run_one(fullfile(here, files(k).name));
        if close_figures, close all; else, drawnow; end
        fprintf('OK    %-34s %6.1f s\n', files(k).name, toc(t));
    catch err
        fprintf('FAIL  %-34s %s\n', files(k).name, err.message);
    end
end
end

function run_one(file)
run(file);
end
