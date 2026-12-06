%% Latin hypercube study of Model D with bifkit: rate constants 0.1x..10x, codimension-1 classes,
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
%% biological regimes and the parameters that control them.
% Requires bifkit_matlab, bk_autophagy_model.m, bk_autophagy_lhs.m, bk_autophagy_lhs_analyse.m.
% The full run (200 samples) takes several hours on one core; with the Parallel Computing Toolbox
% bk_lhs_classify uses parfor. Section 2 shows how to split it into blocks across sessions.
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'lhs_D', 'log', 'run_lhs_model');

%% 1. Run the design in one go [BIFKIT]
cycle_time = 'long';   % every cycle branch runs to its end (step limits only); 'short' with 'sample_wall' seconds gives each parameter set a time limit
out = bk_autophagy_lhs('D', 300, 'cycle_time', cycle_time, ...
                       'save_file', bk_file(EX, 'data', 'lhs_D.mat'), 'csv_file', bk_file(EX, 'data', 'lhs_D_samples.csv'));

%% 2. ...or in blocks (same design: same n_samples and seed), then merge
% o1 = bk_autophagy_lhs('D', 300, 'indices', 1:150,   'save_file', bk_file(EX, 'data', 'lhs_D_part1.mat'));
% o2 = bk_autophagy_lhs('D', 300, 'indices', 151:300, 'save_file', bk_file(EX, 'data', 'lhs_D_part2.mat'));
% out = bk_lhs_merge(bk_file(EX, 'data', 'lhs_D_part*.mat'), 'save_file', bk_file(EX, 'data', 'lhs_D.mat'));

%% 3. Classes, regimes and parameter influence [BIFKIT]
A = bk_autophagy_lhs_analyse('D', out, 'csv_file', bk_file(EX, 'data', 'lhs_D_features.csv'));   bk_savefigs(EX, 'influence');
bk_lhs_report(out);                        bk_savefigs(EX, 'report');
try                                        % one diagram for every class found (as gallery.py)
    bk_autophagy_lhs_gallery('D', out, A);  bk_savefigs(EX, 'gallery');
catch err
    fprintf('gallery not made: %s\n', err.message);
end

%% 4. Look at one sample in detail (recomputed with full seeding) [BIFKIT]
% [model, constraints] = bk_autophagy_model('D');
% bk_lhs_plot_sample(model, out, 7, 'Casp');
bk_runreport(EX.run);
