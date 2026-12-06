%% Latin hypercube study of Model H (Holczer et al. 2020) with bifkit, variants H1, H2, H3, H2m, H3m:
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
%% rate constants 0.1x..10x, codimension-1 classes, regimes and parameter influence.
% Read-out ('death' variable of the regime classification): ATG, autophagy induced when ATG > 0.5.
% H3: the activity weights alfa, beta are held fixed. 100 samples per variant H1, H2, H3.
% H2m, H3m: Models H2 and H3 along total mTORC1 (rapamycin axis), 80 samples, limit cycles not continued.
% The same variants, sample numbers and settings as run_lhs_model.py H1 ... H3m in Python.
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
cycle_time = 'long';   % every cycle branch runs to its end (step limits only); 'short' with 'sample_wall' seconds gives each parameter set a time limit
for key = {'H1', 'H2', 'H3', 'H2m', 'H3m'}
    k = key{1};
    n = 100; if any(strcmp(k, {'H2m', 'H3m'})), n = 80; end      % samples of this variant
    EX = bk_example('autophagy', ['lhs_', k], 'log', 'run_lhs_model');
    % Latin hypercube study [BIFKIT]
    out = bk_autophagy_lhs(k, n, 'cycle_time', cycle_time, ...
                           'save_file', bk_file(EX, 'data', sprintf('lhs_%s.mat', k)), 'csv_file', bk_file(EX, 'data', sprintf('lhs_%s_samples.csv', k)));
    A = bk_autophagy_lhs_analyse(k, out, 'csv_file', bk_file(EX, 'data', sprintf('lhs_%s_features.csv', k)));   bk_savefigs(EX, 'influence');
    bk_autophagy_lhs_gallery(k, out, A);    bk_savefigs(EX, 'gallery');
    bk_runreport(EX.run);
end
