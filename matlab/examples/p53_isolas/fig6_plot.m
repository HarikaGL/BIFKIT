%% Fig 6 of Xu et al. (2026): fold and Hopf loci in the (alpha0, alpha2) plane, parameter set (6).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
set(0, 'DefaultFigureVisible', 'off');
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig6_plot');
dd = EX.data; if ~exist(dd, 'dir'), mkdir(dd); end
S = load(fullfile(dd, 'fig6.mat')); L = S.L;
lp = L(L(:, 2) == 1, :); hb = L(L(:, 2) == 2, :);
sub = hb(:, 4) > 0; sup = hb(:, 4) < 0;
% codimension-2 points reported in the paper (alpha0, alpha2) [BIFKIT]
P = struct('name', {'BT_1', 'BT_2', 'GH_1', 'GH_2', 'CP'}, 'a0', {0.173832, 0.0294804, 0.0268135, 0.0414581, 0.0237192}, ...
           'a2', {12.9394, 3.41721, 3.36347, 1.93607, 3.61787});
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 12 4.8]);
for pnl = 1:2
    ax = subplot(1, 2, pnl); hold(ax, 'on');
    plot(ax, lp(:, 3), lp(:, 1), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'DisplayName', 'LP (fold)');
    plot(ax, hb(sup, 3), hb(sup, 1), 's', 'Color', [1 0 1], 'MarkerFaceColor', [1 0 1], 'MarkerSize', 8, 'DisplayName', 'HB, supercritical (l_1 < 0)');
    plot(ax, hb(sub, 3), hb(sub, 1), 's', 'Color', [1 0 1], 'MarkerSize', 8, 'DisplayName', 'HB, subcritical (l_1 > 0)');
    for k = 1:numel(P)
        plot(ax, P(k).a0, P(k).a2, 'kx', 'MarkerSize', 10, 'LineWidth', 3, 'HandleVisibility', 'off');
        if pnl == 2 || any(strcmp(P(k).name, {'BT_1', 'GH_2'}))       % the three close points are named in the enlargement only
            dy = 0.15; if strcmp(P(k).name, 'BT_2'), dy = -0.3; end
            text(P(k).a0 * 1.04, P(k).a2 + dy, P(k).name, 'Parent', ax, 'Color', 'k', 'FontSize', 11, 'Clipping', 'on');
        end
    end
    plot(ax, NaN, NaN, 'kx', 'MarkerSize', 10, 'LineWidth', 3, 'DisplayName', 'published: BT, GH, CP');
    xlabel(ax, '\alpha_0', 'Interpreter', 'tex'); ylabel(ax, '\alpha_2', 'Interpreter', 'tex'); box(ax, 'on');
    if pnl == 1
        set(ax, 'XScale', 'log'); xlim(ax, [1e-3 0.5]); title(ax, '(a) LP and HB in the (\alpha_0, \alpha_2) plane', 'Interpreter', 'tex');
        lg = legend(ax, 'show'); set(lg, 'Location', 'northwest', 'FontSize', 11);
    else
        xlim(ax, [0.015 0.06]); ylim(ax, [1 5]); title(ax, '(b) enlargement', 'Interpreter', 'tex');
    end
end
bk_savefig(fig, bk_file(EX, 'figures', 'fig6_alpha0_alpha2_loci.png'));   % save the figure
fid = fopen(bk_file(EX, 'data', 'fig6_codim2.txt'), 'w');
v = unique(hb(:, 1));
for k = 1:numel(v) - 1                         % GH: l1 changes sign between consecutive alpha2 on one Hopf branch
    a = hb(hb(:, 1) == v(k), :); b = hb(hb(:, 1) == v(k + 1), :);
    for i = 1:size(a, 1)
        [dmin, j] = min(abs(log(b(:, 3)) - log(a(i, 3))));
        if dmin < 0.08 && sign(a(i, 4)) ~= sign(b(j, 4))
            w = a(i, 4) / (a(i, 4) - b(j, 4));
            fprintf(fid, 'GH  ~ alpha0 = %.5g, alpha2 = %.5g  (l1 changes sign)\n', a(i, 3) + w * (b(j, 3) - a(i, 3)), v(k) + w * (v(k + 1) - v(k)));
        end
    end
end
for k = 1:numel(v) - 1                         % BT: a Hopf point disappears into a fold between consecutive alpha2
    a = hb(hb(:, 1) == v(k), :); b = hb(hb(:, 1) == v(k + 1), :);
    if size(a, 1) ~= size(b, 1)
        fprintf(fid, 'BT  between alpha2 = %.4g and %.4g (number of Hopf points %d -> %d), alpha0 ~ %s\n', v(k), v(k + 1), size(a, 1), size(b, 1), mat2str(a(:, 3)', 4));
    end
end
vl = unique(lp(:, 1)); nl = arrayfun(@(q) sum(lp(:, 1) == q), vl);
fprintf(fid, 'number of folds per alpha2: %s\n', mat2str([vl nl]', 4));
fclose(fid); type(bk_file(EX, 'data', 'fig6_codim2.txt'));
bk_runreport(EX.run);
