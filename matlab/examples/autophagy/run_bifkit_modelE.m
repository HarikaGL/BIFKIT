%% bifkit analysis of Model E: Tavassoly et al. 2015 (CPT Pharmacometrics Syst Pharmacol 4:263)
% Living-cell branch (CASP = 0) against the cisplatin level C (bifurcation parameter 'stress').
% Expected (Python bifkit, same equations, n_grid 12 and 30 agree):
%   LP  stress = 2.6058 and 5.9206: one S-shaped branch, bistable for 2.61 < C < 5.92
%   lower state: autophagy (ATG5 ~0.6, calpain < 0.3, BH3 < 0.17); upper state: calpain switch
%   (calpain ~1, ATG5 ~0.02, Ca ~0.6-0.7, BH3 ~0.37-0.40 > BCL2mit = 0.12, i.e. committed to apoptosis)
%   stable BH3 on the lower branch reaches BCL2mit at C = 5.35; no Hopf points; class LP
% The upper fold (5.92) is the paper's survival threshold (5 < C < 6): beyond it the autophagic
% state no longer exists. Between 2.61 and 5.92 the apoptotic (calpain-high) state is a hidden
% alternative that a transient insult can reach.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'run_bifkit_modelE');
% full analysis of the model [BIFKIT]
[resE, cyE, cE] = bk_autophagy_analyse('E', 'csv', bk_file(EX, 'data', 'run_bifkit_modelE.csv'));
[model, constraints] = bk_autophagy_model('E');
res30 = bk_bifurcation(model, 'stress', [0.01 1000], 'constraints', constraints, 'log_parameter', true, 'n_grid', 30);
bk_summary(res30);
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10 3.8]);
subplot(1, 2, 1); bk_plot(resE, 'BH3', 'ax', gca, 'logx', true, 'show_nonphysical', false, 'title', 'BH3 (apoptosis at 0.12)');
% the level of BH3 above which the model switches to apoptosis (named, so that the legend lists it)
hold(gca, 'on'); plot(gca, [0.01 1000], [0.12 0.12], 'k:', 'LineWidth', 1.5, 'DisplayName', 'apoptosis threshold (BH3 = 0.12)');
subplot(1, 2, 2); bk_plot(resE, 'CALP', 'ax', gca, 'logx', true, 'show_nonphysical', false, 'title', 'calpain');
bk_savefigs(EX);
bk_runreport('run_bifkit_modelE');
