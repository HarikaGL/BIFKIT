%% Fig 9 of Xu et al. (2026): bidirectional isola region of system (11) in the (alpha0, k5) plane.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
set(0, 'DefaultFigureVisible', 'off');
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig9_plot');
dd = EX.data; if ~exist(dd, 'dir'), mkdir(dd); end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 15 9]);
% paper's codimension-2 points (alpha0, k5) [BIFKIT]
P = struct('name', {'DSN_1', 'DSN_2', 'DSN_3', 'DSN_4', 'ZH_1', 'ZH_2'}, ...
           'a0', {1.04231e-3, 26.9992, 3.99689e-2, 0.704097, 1.43065e-3, 0.966412}, ...
           'k5', {0.142865, 0.618175, 0.142865, 0.618175, 0.142865, 0.618175});
if exist(fullfile(dd, 'fig9ab.mat'), 'file')
    S = load(fullfile(dd, 'fig9ab.mat')); L = S.L; lp = L(L(:, 2) == 1, :); hb = L(L(:, 2) == 2, :);
    for pnl = 1:2
        ax = subplot(2, 3, pnl); hold(ax, 'on');
        if pnl == 1
            lo = lp(:, 5) < 4;                    % fold on the low-p53 side / high-p53 side of the isola
            plot(ax, lp(lo, 3), lp(lo, 1), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'DisplayName', 'LP, low p53 side (x < 4)');
            plot(ax, lp(~lo, 3), lp(~lo, 1), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 8, 'LineWidth', 2, 'DisplayName', 'LP, high p53 side (x > 4)');
            title(ax, '(a) LP in the two-parameter plane', 'Interpreter', 'tex');
        else
            plot(ax, hb(hb(:, 4) < 0, 3), hb(hb(:, 4) < 0, 1), 's', 'Color', [1 0 1], 'MarkerFaceColor', [1 0 1], 'MarkerSize', 8, 'DisplayName', 'HB, supercritical (l_1 < 0)');
            plot(ax, hb(hb(:, 4) >= 0, 3), hb(hb(:, 4) >= 0, 1), 's', 'Color', [1 0 1], 'MarkerSize', 8, 'DisplayName', 'HB, subcritical (l_1 > 0)');
            plot(ax, lp(:, 3), lp(:, 1), 'k.', 'DisplayName', 'LP (fold)');
            title(ax, '(b) HB in the two-parameter plane', 'Interpreter', 'tex');
        end
        for k = 1:numel(P)
            if (pnl == 1) == strncmp(P(k).name, 'DSN', 3)
                plot(ax, P(k).a0, P(k).k5, 'kx', 'MarkerSize', 10, 'LineWidth', 3, 'HandleVisibility', 'off');
                text(P(k).a0 * 1.15, P(k).k5 + 0.012, P(k).name, 'Parent', ax, 'FontSize', 11);
            end
        end
        plot(ax, NaN, NaN, 'kx', 'MarkerSize', 10, 'LineWidth', 3, 'DisplayName', 'published: DSN, ZH');
        plot(ax, [1e-4 30], [0.4 0.4], 'k:', 'HandleVisibility', 'off');
        set(ax, 'XScale', 'log'); xlim(ax, [1e-4 30]); ylim(ax, [0.08 0.66]); box(ax, 'on');
        xlabel(ax, '\alpha_0', 'Interpreter', 'tex'); ylabel(ax, 'k_5', 'Interpreter', 'tex');
        lg = legend(ax, 'show'); set(lg, 'Location', 'southeast', 'FontSize', 11);
    end
end
% (c, d) alpha0-diagrams at k5 = 0.4 and 0.461867
S = load(fullfile(dd, 'fig9cd.mat'));
fid = fopen(bk_file(EX, 'data', 'fig9_events.txt'), 'w');
vv = {'x', 'z'}; slots = [3 4; 5 6];
for q = 1:numel(S.k5s)
    r = S.R9{q};
    for v = 1:2
        ax = subplot(2, 3, slots(q, v)); cla(ax); hold(ax, 'on');
        bk_plot(r, vv{v}, 'ax', ax, 'logx', true, 'logy', v == 1, 'show_nonphysical', false, 'xlim', [1e-4 1]);
        xlabel(ax, '\alpha_0', 'Interpreter', 'tex'); yl = vv{v}; if v == 1, yl = 'x (p53)'; end
        ylabel(ax, yl); box(ax, 'on');
        title(ax, sprintf('k_5 = %g: %s vs \\alpha_0', S.k5s(q), vv{v}), 'Interpreter', 'tex');
    end
    [~, lab] = bk_shapes(r, 'z');
    fprintf(fid, 'k5 = %g   (%s)\n', S.k5s(q), lab);
    for b = r.branches(:)', if ~any(b.physical), continue; end, fprintf(fid, '   branch (physical part): closed %d, alpha0 %.4g..%.4g, z %.4g..%.4g\n', b.closed, min(b.lam), max(b.lam), min(b.x(:, 3)), max(b.x(:, 3))); end
    for e = r.events
        if ~bkx_physical(r.sys, e.x', e.lam), continue; end
        l1txt = ''; if strcmp(e.kind, 'HB'), l1txt = sprintf(' l1 = %.3g', ifelse_l1(e)); end
        fprintf(fid, '   %-2s alpha0 = %-11.6g x = %-9.6g y = %-9.6g z = %-9.6g%s\n', e.kind, e.lam, e.x, l1txt);
    end
end
fclose(fid);
bk_savefig(fig, bk_file(EX, 'figures', 'fig9_alpha0_k5.png'));   % save the figure
bk_runreport(EX.run);
