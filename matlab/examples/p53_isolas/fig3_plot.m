%% Fig 3 of Xu et al. (2026) from the bifkit results (run fig35689_compute.m first).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
set(0, 'DefaultFigureVisible', 'off');
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig3_plot');
dd = EX.data; if ~exist(dd, 'dir'), mkdir(dd); end
S = load(fullfile(dd, 'fig3a.mat'));
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 15 4.6]);
cols = {[0.45 0.45 0.45], [0.90 0.55 0.0]};      % one colour per gamma3 (stability: solid / dashed)
for pnl = 1:2
    ax = subplot(1, 3, pnl); hold(ax, 'on');
    qs = find(S.cases(:, 1) == S.cases(2 * pnl, 1))';
    for j = 1:numel(qs)
        q = qs(j); r = S.R3{q};
        % plot the diagram [BIFKIT]
        bk_plot(r, 'x', 'ax', ax, 'logx', true, 'logy', true, 'xlim', [1e-3 3], 'color', cols{j}, ...
                'show_nonphysical', false, 'label', sprintf('\\gamma_3 = %.3f', S.cases(q, 2)));
        for k = 1:numel(S.C3{q}), bk_plot_cycles(r, S.C3{q}{k}, 'x', 'ax', ax, 'color', cols{j}, 'fill', false); end
        [~, lab] = bk_shapes(r, 'x');
        fprintf('gamma_3 = %.3f: %s\n', S.cases(q, 2), lab);   % shape printed, not drawn on the figure
    end
    title(ax, sprintf('(a) \\alpha_1 = %g, \\gamma_3 = 0.095 (grey), 0.105 (orange)', S.cases(2 * pnl, 1)), 'Interpreter', 'tex');
    xlabel(ax, '\alpha_0', 'Interpreter', 'tex'); ylabel(ax, 'x  (p53)');
end
% (b) isola set I, eq. (5) of the paper, and bifkit's classification of alpha0-diagrams on a grid
ax = subplot(1, 3, 3); hold(ax, 'on');
y = linspace(sqrt(2) + 1e-6, 40, 4000);
a1 = 13.1447 * y.^5 ./ ((y.^2 + 2).^(9/4) .* (y.^2 - 0.285714).^(3/4));
g3 = 5.75082 * (y.^2 - 2) .* (y.^2 - 0.285714).^(1/4) ./ (y.^2 + 2).^(9/4);
plot(ax, g3, a1, 'k-', 'LineWidth', 3, 'DisplayName', 'published: isola set I, eq. (5)');
[~, ic] = max(g3); plot(ax, g3(ic), a1(ic), 'kx', 'MarkerSize', 10, 'LineWidth', 3, 'DisplayName', sprintf('published: largest \\gamma_3 on I (%.3g, %.3g)', g3(ic), a1(ic)));
if exist(fullfile(dd, 'fig3b.mat'), 'file')
    G = load(fullfile(dd, 'fig3b.mat')); G = G.G; G(:, 3) = G(:, end);   % column 4: rechecked on alpha0 <= 100
    mk = {'o', 'p', 'd', 's'}; cc = {[0.6 0.6 0.6], [0 0.45 0.74], [0.93 0.69 0.13], [0.47 0.67 0.19]};
    nm = {'BIFKIT: no fold', 'BIFKIT: isola', 'BIFKIT: mushroom', 'BIFKIT: Z/S-shaped, or far fold beyond \alpha_0 = 100'};
    for c = 0:3
        s = G(:, 3) == c; if ~any(s), continue; end
        plot(ax, G(s, 1), G(s, 2), mk{c + 1}, 'Color', cc{c + 1}, 'MarkerFaceColor', cc{c + 1}, 'MarkerSize', 8, 'DisplayName', nm{c + 1});
    end
end
xlabel(ax, '\gamma_3', 'Interpreter', 'tex'); ylabel(ax, '\alpha_1', 'Interpreter', 'tex'); box(ax, 'on');
lg = legend(ax, 'show'); set(lg, 'Location', 'northeast', 'FontSize', 11);
title(ax, '(b) isola variety in the (\gamma_3, \alpha_1) plane', 'Interpreter', 'tex');
bk_savefig(fig, bk_file(EX, 'figures', 'fig3_mushroom_and_isola_set.png'));   % save the figure
bk_runreport(EX.run);
