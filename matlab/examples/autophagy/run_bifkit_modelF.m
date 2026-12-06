%% bifkit analysis of Model F: Hajdu et al. 2023 (IJMS 24:7671), AMPK-mTORC1-ULK1-REG
% Expected (Python bifkit):
%   HB_super stress = 0.0205 (l1 = -63.6) and 2.6851 (l1 = -0.75), joined by one branch of stable
%   cycles (period 4.44..4.93; a Hopf-to-Hopf branch as in Model A)
%   LP stress = 0.5744: the resting branch (mTOR high, ULK1 ~0) ends here
%   stable states: rest (to 0.574) and a primed state (AMPK ~0.31) for S < 0.0205
%   -> the oscillation and rest coexist for ~0.04-0.06 < S < 0.574 (hysteresis, checked by simulation)
%   class: LP+HB_super
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'run_bifkit_modelF');
% full analysis of the model [BIFKIT]
[resF, cyF, cF] = bk_autophagy_analyse('F', 'csv', bk_file(EX, 'data', 'run_bifkit_modelF.csv'));
for k = 1:numel(cyF)
    if ~isempty(cyF{k}.lam)
        figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6.4 4.8]); plot(cyF{k}.lam, cyF{k}.period, '.-', 'Color', [0 0.5 0], 'MarkerSize', 12); set(gca, 'XScale', 'log');
        xlabel('stress'); ylabel('period'); title(sprintf('Model F: cycles from the Hopf point at %.4g', cyF{k}.hopf.lam));
    end
end
bk_savefigs(EX);
bk_runreport('run_bifkit_modelF');
