%% Figures of the LHS study (report section 15, Figs 22-28) from the results of run_lhs_modelA..H.m
% Requires bifkit_matlab, bk_autophagy_model.m, bk_autophagy_lhs_analyse.m, bk_autophagy_lhs_gallery.m,
% bk_autophagy_lhs_simulate.m and matlab/data/autophagy/lhs_<KEY>/lhs_<KEY>.mat (variable 'out') written by
% run_lhs_modelA.m ... run_lhs_modelH.m. Figures: matlab/figures/autophagy/lhs_all_models/.
%   Fig 22  regime and feature prevalence across the four models   (section 1)
%   Fig 24  parameter-influence heatmaps                           (section 2, by bk_autophagy_lhs_analyse)
%   Figs 25-28  galleries of diagram classes                       (section 3)
%   Fig 23  simulation checks of unusual samples                   (section 4)
% The samples of section 4 are picked from the results of your run (the first sample with each feature).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'lhs_all_models', 'log', 'run_lhs_figures');
keys = {'A', 'B', 'C', 'D', 'E', 'F', 'H1', 'H2', 'H3'}; R = struct();   % H1-H3: run_lhs_modelH.m (Model G has no LHS: event-driven)
for kk = 1:numel(keys)
    k = keys{kk};
    L = load(fullfile(EX.root, 'data', 'autophagy', ['lhs_', k], sprintf('lhs_%s.mat', k)), 'out');   % written by run_lhs_model*.m
    R.(k).out = L.out;
    R.(k).A = bk_autophagy_lhs_analyse(k, L.out, 'plot', true);
end
bk_savefigs(EX, 'influence');

%% 1. Prevalence (Fig 22) [BIFKIT]
regs = {'survival only (no death state)', 'graded / monostable death threshold', ...
        'reversible switch (hysteresis)', 'irreversible switch', 'dead or oscillating at baseline'};
feats = {'multistable', 'tristable', 'two_survival_states', 'detached', 'isola', 'mushroom', ...
         'HB_super', 'HB_sub', 'stable_cycles', 'no_state', 'LPC', 'PD', 'HOM', 'SNIPER'};
nk = numel(keys); P = zeros(nk, numel(regs)); N = zeros(nk, numel(feats));
for r = 1:nk
    F = R.(keys{r}).A.F; F = F(~[F.error]);
    for q = 1:numel(regs), P(r, q) = 100 * mean(strcmp({F.regime}, regs{q})); end
    for q = 1:numel(feats), N(r, q) = sum(arrayfun(@(f) double(f.(feats{q})) > 0, F)); end
end
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 14 4.2], 'Name', 'LHS prevalence');
subplot(1, 2, 1); barh(flipud(P), 'stacked');
set(gca, 'YTick', 1:nk, 'YTickLabel', fliplr({'A NRF2', 'B general', 'C ER stress', 'D Bcl2 switch', 'E cisplatin', 'F ULK1 oscillator', 'H1 direct loop', 'H2 extra element', 'H3 multiphosph.'})); xlim([0 100]);
xlabel('% of samples'); legend({'death never reached', 'graded', 'reversible switch', 'irreversible switch', ...
    'dead / oscillating at baseline'}, 'Location', 'southoutside', 'NumColumns', 3); title('Biological regime');
subplot(1, 2, 2); imagesc(N); colormap(gca, flipud(gray)); cb = colorbar; ylabel(cb, 'number of samples with the feature');
for r = 1:nk                                    % the numbers: white on dark cells, black on light cells
    for q = 1:numel(feats)
        tc = [0 0 0]; if N(r, q) > 0.5 * max(N(:)), tc = [1 1 1]; end
        text(q, r, num2str(N(r, q)), 'HorizontalAlignment', 'center', 'Color', tc);
    end
end
set(gca, 'XTick', 1:numel(feats), 'XTickLabel', strrep(feats, '_', ' '), 'XTickLabelRotation', 50, ...
    'YTick', 1:nk, 'YTickLabel', keys); title('Number of samples showing each feature');
bk_savefigs(EX, 'prevalence');

%% 3. Galleries (Figs 25-28) [BIFKIT]
for kk = 1:numel(keys)
    k = keys{kk};
    R.(k).picked = bk_autophagy_lhs_gallery(k, R.(k).out, R.(k).A);
end
bk_savefigs(EX, 'gallery');

%% 4. Simulation checks (Fig 23): first sample with no stable steady state (A), with period [BIFKIT]
%     doubling (A) and with a Hopf point (C) in your run
FA = R.A.A.F(~[R.A.A.F.error]);
i58 = find([FA.no_state], 1); i35 = find([FA.PD] > 0, 1);
if ~isempty(i58)
    bk_autophagy_lhs_simulate('A', R.A.out, FA(i58).index, 0.05, 8000);
    bk_autophagy_lhs_simulate('A', R.A.out, FA(i58).index, 20, 8000);
end
if ~isempty(i35)            % compare stress values on either side of the PD points of that sample
    bk_autophagy_lhs_simulate('A', R.A.out, FA(i35).index, 0.02, 3000);
    bk_autophagy_lhs_simulate('A', R.A.out, FA(i35).index, 0.04, 3000);
end
FC = R.C.A.F(~[R.C.A.F.error]); iC = find([FC.HB_super] > 0, 1);
if ~isempty(iC)
    bk_autophagy_lhs_simulate('C', R.C.out, FC(iC).index, 0.03, 1000, 'window', 10);
end
bk_savefigs(EX, 'simulation');
bk_runreport(EX.run);
