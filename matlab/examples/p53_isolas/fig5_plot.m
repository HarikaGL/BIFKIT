%% Fig 5 of Xu et al. (2026) from the bifkit results (run fig35689_compute.m first).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
set(0, 'DefaultFigureVisible', 'off');
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig5_plot');
dd = EX.data; if ~exist(dd, 'dir'), mkdir(dd); end
S = load(fullfile(dd, 'fig5ab.mat'));
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 15 4.6]);
% (a) gamma3 = 0.05: isola + main branch [BIFKIT]
ax = subplot(1, 3, 1);
bk_plot(S.R5{1}, 'x', 'ax', ax, 'logx', true, 'logy', true, 'xlim', [1e-3 3], 'legend', true, 'show_nonphysical', false);
title(ax, '(a) \alpha_1 = 2, \gamma_3 = 0.05', 'Interpreter', 'tex'); xlabel(ax, '\alpha_0', 'Interpreter', 'tex'); ylabel(ax, 'x  (p53)');
% (b) nested isolas
ax = subplot(1, 3, 2); hold(ax, 'on');
cols = lines(5);
for q = 1:numel(S.R5)
    r = S.R5{q};
    for b = r.branches(:)'
        if ~b.closed, continue; end
        st = b.stable & b.physical; ys = b.x(:, 1); yu = ys; ys(~st) = NaN; yu(st) = NaN;
        plot(ax, b.lam, ys, '-', 'Color', cols(q, :), 'LineWidth', 3, 'HandleVisibility', 'off');
        plot(ax, b.lam, yu, '--', 'Color', cols(q, :), 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    plot(ax, NaN, NaN, '-', 'Color', cols(q, :), 'LineWidth', 3, 'DisplayName', sprintf('\\gamma_3 = %.2f', S.g3s(q)));
    ev = r.events; ev = ev(arrayfun(@(e) bkx_physical(r.sys, e.x', e.lam), ev));
    for e = ev
        if strcmp(e.kind, 'LP'), plot(ax, e.lam, e.x(1), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'HandleVisibility', 'off'); end
        if strcmp(e.kind, 'HB'), plot(ax, e.lam, e.x(1), 'ms', 'MarkerFaceColor', 'm', 'MarkerSize', 8, 'HandleVisibility', 'off'); end
    end
end
plot(ax, NaN, NaN, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'DisplayName', 'LP (fold)');
plot(ax, NaN, NaN, 'ms', 'MarkerFaceColor', 'm', 'MarkerSize', 8, 'DisplayName', 'HB (Hopf)');
set(ax, 'XScale', 'log'); xlim(ax, [3e-2 3]); box(ax, 'on'); legend(ax, 'show', 'Location', 'northwest');
xlabel(ax, '\alpha_0'); ylabel(ax, 'x  (p53)'); title(ax, '(b) nested isolas of equilibria, \alpha_1 = 2');
% (c) LP and HB in the (alpha0, gamma3) plane for alpha1 = 1.5 (light) and 2 (full colour)
ax = subplot(1, 3, 3); hold(ax, 'on');
c_lp = {[0.6 0.6 0.6], [0 0 0]}; c_hb = {[1 0.6 1], [1 0 1]}; a1s = [1.5 2];
for q = 1:2
    T = load(fullfile(dd, sprintf('fig5c_a1_%g.mat', a1s(q)))); L = T.L;
    lp = L(L(:, 2) == 1, :); hb = L(L(:, 2) == 2, :);
    plot(ax, lp(:, 3), lp(:, 1), 'o', 'Color', c_lp{q}, 'MarkerFaceColor', c_lp{q}, 'MarkerSize', 8, ...
         'DisplayName', sprintf('LP, \\alpha_1 = %g', a1s(q)));
    plot(ax, hb(:, 3), hb(:, 1), 's', 'Color', c_hb{q}, 'MarkerFaceColor', c_hb{q}, 'MarkerSize', 8, 'DisplayName', sprintf('HB, \\alpha_1 = %g', a1s(q)));
    % the isola disappears at the largest gamma3 with a pair of folds on it
    g = unique(lp(:, 1)); two = g(arrayfun(@(v) sum(lp(:, 1) == v), g) >= 2);
    gtop = max(two); gnext = min(g(g > gtop)); if isempty(gnext), gnext = gtop; end
    plot(ax, mean(lp(lp(:, 1) == gtop, 3)), (gtop + gnext) / 2, '+', 'Color', c_lp{q}, 'LineWidth', 3, ...
         'MarkerSize', 13, 'DisplayName', sprintf('isola disappears near (%.3g, %.3g)', mean(lp(lp(:, 1) == gtop, 3)), (gtop + gnext) / 2));
end
set(ax, 'XScale', 'log'); xlim(ax, [1e-2 3]); box(ax, 'on'); lg = legend(ax, 'show'); set(lg, 'Location', 'northwest', 'FontSize', 11);
xlabel(ax, '\alpha_0'); ylabel(ax, '\gamma_3'); title(ax, '(c) LP and HB in the two-parameter plane');
bk_savefig(fig, bk_file(EX, 'figures', 'fig5_isolas_of_equilibria.png'));   % save the figure
fid = fopen(bk_file(EX, 'data', 'fig5_events.txt'), 'w');
for q = 1:numel(S.R5)
    r = S.R5{q}; ev = r.events; ev = ev(arrayfun(@(e) bkx_physical(r.sys, e.x', e.lam), ev));
    [~, lab] = bk_shapes(r, 'x');
    fprintf(fid, 'gamma3 = %.2f   (%s)\n', S.g3s(q), lab);
    for e = ev
        l1txt = ''; if strcmp(e.kind, 'HB'), l1txt = sprintf(' l1 = %.3g', ifelse_l1(e)); end
        fprintf(fid, '   %-2s alpha0 = %-12.6g x = %-9.6g y = %-9.6g%s\n', e.kind, e.lam, e.x(1), e.x(2), l1txt);
    end
end
fclose(fid); type(bk_file(EX, 'data', 'fig5_events.txt'));
bk_runreport(EX.run);
