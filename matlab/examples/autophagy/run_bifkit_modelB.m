%% bifkit analysis of Model B: Kapuy et al. 2021 (Cell Death Dis 12:309), general model
% Expected (Python bifkit):
%   HB_super  stress = 0.2437 (l1 = -14.3)  and 1.6422 (l1 = -8.7): joined by stable cycles, period 3.6..10
%   LP        stress = 3.5138          (death state appears)
%   HB_sub    stress = 9.6069 (l1 = +28.3): the autophagy state loses stability here
%   The unstable cycles born at 9.61 run back to stress 3.89, fold there (LPC) and become STABLE
%   large-amplitude cycles for stress 3.90..4.92 (period 52..66 min, DEATH swinging 0.003..0.86).
%   bifkit ends the branch at 4.92, where the cycle touches a saddle: homoclinic (SLC).
%   -> for stress 3.9..4.9 three attractors coexist: autophagy steady state, death steady state and
%      a slow relaxation oscillation between them. Confirmed by simulation (section 3).
%   class: LP+HB_super+HB_sub+LPC+HOM
% Run time: about 1 min (steady states) + 20 min (the cycles from the subcritical Hopf point).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'run_bifkit_modelB');

% full analysis of the model [BIFKIT]
[resB, cyB, cB] = bk_autophagy_analyse('B', 'csv', bk_file(EX, 'data', 'run_bifkit_modelB.csv'));

%% 2. End of the cycle branch from the subcritical Hopf point: SNIPER or homoclinic? [BIFKIT]
for k = 1:numel(cyB)
    if ~isempty(cyB{k}.end_type) && ~strcmp(cyB{k}.end_type, 'Hopf-Hopf connection')
        bk_plot_cycle_scaling(cyB{k});
        fprintf('cycles from HB %.4g end at stress %.4g: %s (%s)\n', cyB{k}.hopf.lam, ...
                cyB{k}.end_info.lam_end, cyB{k}.end_type, cyB{k}.end_info.basis);
    end
end

%% 3. Simulation check of the coexisting oscillation (stress = 4.5) [BIFKIT]
modelB = bk_autophagy_model('B');
iD = find(strcmp(modelB.var_names, 'DEATH')); iA = find(strcmp(modelB.var_names, 'AUEX'));
starts = {[0.5 0.5 0.5 0.5 0.5 0.5]', [1e-4 0.07 0.04 0.6 0.002 0.004]', [0.9 0.05 0.9 0.02 0.9 0.9]'};
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 3.6]);
for j = 1:numel(starts)
    [t, x] = bk_simulate(modelB, 'x0', starts{j}, 't_end', 600, 'parameters', struct('stress', 4.5), 'n_points', 6000);
    subplot(1, 3, j); plot(t, x(:, iD), 'k', t, x(:, iA), 'b', 'LineWidth', 2.25);
    xlabel('time (min)'); ylabel('activity'); legend('DEATH', 'AUEX'); title(sprintf('stress 4.5, start %d', j));
end
bk_savefigs(EX);
bk_runreport('run_bifkit_modelB');
