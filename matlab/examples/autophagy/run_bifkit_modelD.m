%% bifkit analysis of Model D: Kapuy et al. 2013 (Mol BioSyst 9:296), Bcl2-Beclin1-caspase switch
% Expected (Python bifkit):
%   control      : LP 0.5968 (autophagy state lost) and LP -0.0339 (apoptotic state lost); class LP
%   kibc1 = 10   : LP 0.3776 / -0.0708        kicp1 = 0    : LP 0.1192 / -0.1002
%   kdb22 = 0    : LP 0.6141 / +0.1908 (reversible switch)   kdb22 = 0.2 : LP 0.5799 / -0.2673
%   kicp1 = 0.7  : one LP at 0.1741 (apoptotic state appears; autophagy state never lost)
%   kibc1 = 0, and no feedback loops: non-singular (graded response)
%   no Hopf points in any case.
% Note: Bcl2 total diverges as stress -> -kdb2/kdb21 = -0.025, so the autophagy branch ends there.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'run_bifkit_modelD');

% full analysis of the model [BIFKIT]
[resD, ~, cD] = bk_autophagy_analyse('D', 'csv', bk_file(EX, 'data', 'run_bifkit_modelD.csv'));

%% Feedback perturbations (paper Figs 4-6) [BIFKIT]
[model, constraints] = bk_autophagy_model('D');
cases = {'control', struct(); 'kibc1 = 0', struct('kibc1', 0); 'kibc1 = 10', struct('kibc1', 10);
         'kicp1 = 0', struct('kicp1', 0); 'kicp1 = 0.7', struct('kicp1', 0.7);
         'kdb22 = 0', struct('kdb22', 0); 'kdb22 = 0.2', struct('kdb22', 0.2);
         'no feedback', struct('kibc1', 0, 'kdb22', 0, 'kicp1', 0.15)};
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 15 6]);
for j = 1:size(cases, 1)
    res = bk_bifurcation(model, 'stress', [-0.5 3], 'parameters', cases{j,2}, 'constraints', constraints, ...
                         'log_parameter', false, 'n_grid', 30);
    c = bk_classify(res);
    lp = [c.events(strcmp({c.events.type}, 'LP')).lam];
    fprintf('%-12s %-14s folds at stress %s\n', cases{j,1}, c.label, mat2str(unique(round(lp, 4))));
    subplot(2, 4, j); bk_plot(res, 'Casp', 'ax', gca, 'xlim', [-0.5 2], 'ylim', [0 1.05], ...
                               'show_nonphysical', false, 'title', cases{j,1});
end
bk_savefigs(EX);
bk_runreport('run_bifkit_modelD');
