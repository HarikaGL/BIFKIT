%% bifkit analysis of Model C: Holczer et al. 2025 (IJMS 26:10961), ER stress
% Expected (Python bifkit, n_grid = 30):
%   tunicamycin (TG = 0)  : LP 13.1135 only; bistable from below 0 to 13.11; class LP
%   thapsigargin TG = 0.1 : LP 5.0648
%   thapsigargin TG = 0.25: the autophagy state lies on an ISOLA, folds at -0.0755 and 2.2782
%   DTT (kapa = 5)        : LP 6.2854 (plus a small isola at negative stress)
%   inducer kaua = 10     : no fold up to stress 60 (non-singular): autophagy never lost
%   no Hopf points, no limit cycles in any case.
% IMPORTANT: with the default n_grid = 12 over [-0.4 30] bifkit misses the TG = 0.25 isola (it falls
% between grid values). Use n_grid = 30 or a narrower range, as below.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'run_bifkit_modelC');
% model [BIFKIT]
[model, constraints] = bk_autophagy_model('C');

cases = {'tunicamycin (TG = 0)', struct();
         'thapsigargin TG = 0.1', struct('TG', 0.1);
         'thapsigargin TG = 0.25', struct('TG', 0.25);
         'DTT (kapa = 5)', struct('kapa', 5);
         'autophagy inducer kaua = 10', struct('kaua', 10)};
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 15 6]);
% the ten panels are made row by row, so that their letters run (a)-(e) in the top row and (f)-(j) below (as the Python version) [BIFKIT]
axs = gobjects(1, 10); for q = 1:10, axs(q) = subplot(2, 5, q); end
for j = 1:size(cases, 1)
    rng_j = [-0.4 30]; if j == 5, rng_j = [-0.4 60]; end
    res = bk_bifurcation(model, 'stress', rng_j, 'parameters', cases{j,2}, 'constraints', constraints, ...
                         'log_parameter', false, 'n_grid', 30);
    c = bk_classify(res);
    fprintf('\n%s: %s | %s\n', cases{j,1}, c.label, c.shape_label);
    T = bk_events_table(res, true);
    for e = T(:)', if strcmp(e.type, 'LP'), fprintf('   fold at stress %.4f\n', e.value); end, end
    bk_plot(res, 'APOA', 'ax', axs(j), 'xlim', [-0.4 20], 'show_nonphysical', false, 'title', cases{j,1});
    bk_plot(res, 'AUTA', 'ax', axs(j + 5), 'xlim', [-0.4 20], 'show_nonphysical', false, 'title', 'AUT-A');
end
bk_savefigs(EX);
bk_runreport('run_bifkit_modelC');
