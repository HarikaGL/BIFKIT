%% bifkit analysis of Model A: Kapuy et al. 2018 (Antioxidants 7:39), NRF2-AMPK-mTOR
% Requires bifkit_matlab on the path, and bk_autophagy_model.m / bk_autophagy_analyse.m (this folder).
% Expected (Python bifkit, same equations and options):
%   HB_super  stress = 0.1803 (l1 = -2.8)   and 1.3991 (l1 = -9.3)
%   the two Hopf points are joined by one branch of stable cycles (Hopf-Hopf connection), period 3.7..10.9
%   LP        stress = 2.2638, 2.9376, 3.9975, 4.4612   (one S-shaped curve folded three times)
%   stable states: autophagy (to 4.461), death-intermediate (2.264..4.461), death (from 2.938)
%   -> bistable 2.264..2.938, TRISTABLE 2.938..4.461
%   class: LP+HB_super
% Run time: about 3 min (steady states) + 4 min (cycles).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'run_bifkit_modelA');

% full analysis of the model [BIFKIT]
[resA, cyA, cA] = bk_autophagy_analyse('A', 'csv', bk_file(EX, 'data', 'run_bifkit_modelA.csv'));

%% Period along the branch of limit cycles
% Both Hopf points are supercritical (l1 = -2.8 and -9.3) and every cycle on the branch is stable:
% one branch of cycles runs from one Hopf point to the other, with no fold of cycles.
for k = 1:numel(cyA)
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6.4 4.8]); plot(cyA{k}.lam, cyA{k}.period, '.-', 'Color', [0 0.5 0], 'MarkerSize', 12); xlabel('stress'); ylabel('period');
    title(sprintf('Model A: cycles from the Hopf point at %.4g', cyA{k}.hopf.lam));
end

%% Close-up of the folded death branch (tristability 2.94..4.46) [BIFKIT]
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10 4]);
subplot(1, 2, 1); bk_plot(resA, 'DEATH', 'ax', gca, 'xlim', [2 5], 'show_nonphysical', false, 'title', 'DEATH');
subplot(1, 2, 2); bk_plot(resA, 'AUTA', 'ax', gca, 'xlim', [2 5], 'show_nonphysical', false, 'title', 'autophagy inducer');

%% Phase portrait between the two Hopf points (stress = 0.7), projected on the plane (AMPK, mTOR) [BIFKIT]
% The model has six variables, so the trajectories start with the other four at their steady-state values.
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.6 4.8]);
bk_phase_portrait(resA, 'AMPK', 'mTOR', 0.7, 'cycles', cyA, 'ax', gca);
bk_savefigs(EX);
bk_runreport('run_bifkit_modelA');
