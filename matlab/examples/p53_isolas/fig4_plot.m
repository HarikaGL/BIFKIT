%% Fig 4(a,b) of Xu et al. (2026): Hopf locus, folds of cycles, nested isolas of limit cycles.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
set(0, 'DefaultFigureVisible', 'off');
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig4_plot');
dd = EX.data; if ~exist(dd, 'dir'), mkdir(dd); end
S = load(fullfile(dd, 'fig4_cycles.mat')); D = S.D;
fd = fullfile(dd, 'fig4_dense052.mat');      % alpha0 = 0.052 traced with ds_max = 0.01 (for A and B)
if exist(fd, 'file'), Z = load(fd); D(abs([D.a0] - 0.052) < 1e-12).cycles = {Z.cy}; end
good = @(cy) numel(cy.lam) >= 3 && max(cy.xmax(:, 2) - cy.xmin(:, 2)) > 1e-3;
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 13 5]);
% (a) two-parameter plane: gamma3 horizontal, alpha0 vertical [BIFKIT]
ax = subplot(1, 2, 1); hold(ax, 'on');
if exist(fullfile(dd, 'fig4_hopf.mat'), 'file')
    H = load(fullfile(dd, 'fig4_hopf.mat')); L = H.L; hb = L(L(:, 2) == 2, :);
    plot(ax, hb(hb(:, 4) < 0, 1), hb(hb(:, 4) < 0, 3), 's', 'Color', [1 0 1], 'MarkerFaceColor', [1 0 1], 'MarkerSize', 8, 'DisplayName', 'HB, supercritical');
    plot(ax, hb(hb(:, 4) >= 0, 1), hb(hb(:, 4) >= 0, 3), 's', 'Color', [1 0 1], 'MarkerSize', 8, 'DisplayName', 'HB, subcritical');
end
lpc = zeros(0, 2);
for d = D
    for k = 1:numel(d.cycles)
        cy = d.cycles{k}; if ~good(cy), continue; end
        e = cy.events(strcmp({cy.events.kind}, 'LPC'));
        e = e([e.lam] > 5e-5 & [e.lam] < 0.25);
        hl = arrayfun(@(q) q.lam, d.res.events(strcmp({d.res.events.kind}, 'HB')));
        for j = 1:numel(e)                    % skip a 'fold' at a Hopf end (amplitude through zero) and repeats
            if ~isempty(hl) && min(abs(hl - e(j).lam)) < 5e-3 * e(j).lam, continue; end
            if ~isempty(lpc) && any(abs(lpc(:, 1) - e(j).lam) < 1e-3 * e(j).lam & lpc(:, 2) == d.a0), continue; end
            lpc = [lpc; e(j).lam, d.a0]; %#ok<AGROW>
        end
    end
end
plot(ax, lpc(:, 1), lpc(:, 2), 'kd', 'MarkerFaceColor', 'w', 'MarkerSize', 8, 'LineWidth', 2.5, 'DisplayName', 'LPC (fold of cycles)');
plot(ax, [1.45876e-4 0.152596], [0.0490968 0.0456287], 'kx', 'MarkerSize', 10, 'LineWidth', 3, 'DisplayName', 'published: GH_1, GH_2');
plot(ax, 0.036, 0.0545, 'k+', 'MarkerSize', 13, 'LineWidth', 3, 'DisplayName', 'published: centre of the isola');
for a0 = [0.052 0.053 0.054], plot(ax, [5e-5 0.25], [a0 a0], 'k:', 'HandleVisibility', 'off'); end
set(ax, 'XScale', 'log'); xlim(ax, [5e-5 0.25]); ylim(ax, [0.044 0.056]); box(ax, 'on');
xlabel(ax, '\gamma_3', 'Interpreter', 'tex'); ylabel(ax, '\alpha_0', 'Interpreter', 'tex');
lg = legend(ax, 'show'); set(lg, 'Location', 'southwest', 'FontSize', 11);
title(ax, '(a) Hopf locus and folds of limit cycles', 'Interpreter', 'tex');
% (b) nested isolas of limit cycles at alpha0 = 0.052, 0.053, 0.054
ax = subplot(1, 2, 2); hold(ax, 'on'); cols = {[0.13 0.55 0.13], [0.90 0.55 0.0], [0.1 0.1 0.1]};
fid = fopen(bk_file(EX, 'data', 'fig4_isolas.txt'), 'w');
a0s = [0.052 0.053 0.054];
for q = 1:3
    d = D(abs([D.a0] - a0s(q)) < 1e-12);
    for k = 1:numel(d.cycles)
        cy = d.cycles{k}; if ~good(cy), continue; end
        for part = {cy.xmax(:, 2), cy.xmin(:, 2)}
            v = part{1}; vs = v; vs(~cy.stable) = NaN; vu = v; vu(cy.stable) = NaN;
            plot(ax, cy.lam, vs, '-', 'Color', cols{q}, 'LineWidth', 3, 'HandleVisibility', 'off');
            plot(ax, cy.lam, vu, ':', 'Color', cols{q}, 'LineWidth', 2.25, 'HandleVisibility', 'off');
        end
        e = cy.events(strcmp({cy.events.kind}, 'LPC'));
        for j = 1:numel(e)
            [~, i] = min(abs(cy.lam - e(j).lam));
            plot(ax, e(j).lam, cy.xmax(i, 2), 'kd', 'MarkerFaceColor', 'w', 'MarkerSize', 8, 'LineWidth', 2.5, 'HandleVisibility', 'off');
        end
        plot(ax, NaN, NaN, '-', 'Color', cols{q}, 'LineWidth', 3, 'DisplayName', sprintf('\\alpha_0 = %g', a0s(q)));
        fprintf(fid, 'alpha0 = %g: isola of limit cycles, LPC at gamma3 = %s, period %.4g..%.4g, %s\n', a0s(q), ...
                mat2str([e.lam], 6), min(cy.period), max(cy.period), cy.end);
        if q == 1
            for pt = [0.0141589 0.0242801]
                for st = [false true]
                    [mu, T] = interp_mult(cy, pt, st);
                    if ~isnan(mu), fprintf(fid, '   gamma3 = %.6g, %s cycle: nontrivial multiplier %.6g, period %.5g\n', pt, stab_word(st), mu, T); end
                end
            end
        end
    end
end
% points A and B of the paper on the largest isola
d = D(abs([D.a0] - 0.052) < 1e-12); cy = d.cycles{1};
pa = {0.0141589, false, 'A'; 0.0242801, true, 'B'};
for j = 1:2
    [mu, ~, ym] = interp_mult(cy, pa{j, 1}, pa{j, 2});
    plot(ax, pa{j, 1}, ym, 'kx', 'MarkerSize', 10, 'LineWidth', 3, 'HandleVisibility', 'off');
    text(pa{j, 1}, ym, ['  ' pa{j, 3}], 'Parent', ax, 'FontSize', 13, 'VerticalAlignment', 'bottom');
    fprintf(fid, 'point %s: gamma3 = %.6g, |mu| = %.4g\n', pa{j, 3}, pa{j, 1}, mu);   % written to the text file, not drawn
end
fclose(fid);
plot(ax, NaN, NaN, 'kd', 'MarkerFaceColor', 'w', 'MarkerSize', 8, 'LineWidth', 2.5, 'DisplayName', 'LPC (fold of cycles)');
plot(ax, NaN, NaN, 'kx', 'MarkerSize', 10, 'LineWidth', 3, 'DisplayName', 'published \gamma_3 of points A and B');
xlabel(ax, '\gamma_3', 'Interpreter', 'tex'); ylabel(ax, 'max / min of y (Mdm2) over the cycle'); box(ax, 'on');
lg = legend(ax, 'show'); set(lg, 'Location', 'northeast');
title(ax, '(b) nested isolas of limit cycles (solid stable, dotted unstable)', 'Interpreter', 'tex');
bk_savefig(fig, bk_file(EX, 'figures', 'fig4_isolas_of_limit_cycles.png'));   % save the figure
type(bk_file(EX, 'data', 'fig4_isolas.txt'));
bk_runreport(EX.run);
