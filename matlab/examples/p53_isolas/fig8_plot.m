%% Fig 8 of Xu et al. (2026): deformed isolas of system (11) with respect to k5.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
set(0, 'DefaultFigureVisible', 'off');
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig8_plot');
dd = EX.data; if ~exist(dd, 'dir'), mkdir(dd); end
S = load(fullfile(dd, 'fig8.mat'));
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 12 4.8]); cols = lines(numel(S.a0s));
vars = {'x', 'z'};
fid = fopen(bk_file(EX, 'data', 'fig8_events.txt'), 'w');
for pnl = 1:2
    ax = subplot(1, 2, pnl); hold(ax, 'on');
    for q = 1:numel(S.a0s)
        % plot the diagram [BIFKIT]
        bk_plot(S.R8{q}, vars{pnl}, 'ax', ax, 'color', cols(q, :), 'show_nonphysical', false, 'logy', pnl == 1, ...
                'xlim', [0 1], 'label', sprintf('\\alpha_0 = %g', S.a0s(q)));
    end
    xlabel(ax, 'k_5', 'Interpreter', 'tex'); yl = vars{pnl}; if pnl == 1, yl = 'x (p53)'; end
    ylabel(ax, yl); box(ax, 'on');
    if pnl == 1
        % legend of the named lines only (one entry per value of alpha_0)
        hn = flipud(findobj(ax, 'Type', 'line', '-not', 'DisplayName', ''));
        lg = legend(ax, hn, get(hn, {'DisplayName'})); set(lg, 'Location', 'northeast');
    end
    title(ax, sprintf('(%s) %s vs DNA damage k_5', char('a' + pnl - 1), vars{pnl}), 'Interpreter', 'tex');
end
for q = 1:numel(S.a0s)
    r = S.R8{q}; [~, lab] = bk_shapes(r, 'z');
    fprintf(fid, 'alpha0 = %g   (%s)\n', S.a0s(q), lab);
    for e = r.events
        if bkx_physical(r.sys, e.x', e.lam), fprintf(fid, '   %-2s k5 = %-10.6g x = %-9.6g y = %-9.6g z = %-9.6g\n', e.kind, e.lam, e.x); end
    end
end
fclose(fid);
bk_savefig(fig, bk_file(EX, 'figures', 'fig8_k5_isolas.png'));   % save the figure
bk_runreport(EX.run);
