function st = ppm_compare_report(R, figdir)
%PPM_COMPARE_REPORT  Compare bifkit and the pseudo-potential search with the inverse method on a
%   set of ppMISA samples (ppm_run_block / ppm_merge_blocks), print the agreement, the class
%   counts and the misses with their causes, and draw two figures.
%   st = ppm_compare_report(R)                 figures not saved
%   st = ppm_compare_report(R, EX)             EX from bk_example: saves <name>_classes.png and <name>_gallery.png
%                                              in the figures folder of that example
%   The inverse method is the reference: its folds are exact (Newton on f = df/dB = 0) and its
%   steady-state curve is traced over the whole bounded state box, so it cannot miss a branch.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, figdir = ''; end
c = R.cmp; n = numel(c);
ni = {c.name_inv}; nb = {c.name_bk}; np = {c.name_pot};
canon = {'monostable', 'BsF', 'BsB', 'L-BsF', 'L-BsB', 'BsF-R', 'BsB-R', 'L-Bs-R', 'tristable', ''};
nonc = @(s) ~ismember(s, canon);
st.n = n;
st.agree_bk = strcmp(nb, ni); st.agree_pot = strcmp(np, ni);
bist = ~strcmp(ni, 'monostable');
st.n_multistable = sum(bist);
st.n_noncanonical = sum(nonc(ni));
% fold locations where the names agree [BIFKIT]
st.err_bk = NaN(1, n); st.err_pot = NaN(1, n);
for k = 1:n
    if st.agree_bk(k) && numel(c(k).SN_bk) == numel(c(k).SN_inv) && ~isempty(c(k).SN_inv)
        st.err_bk(k) = max(abs(c(k).SN_bk - c(k).SN_inv) ./ c(k).SN_inv);
    end
    if st.agree_pot(k) && numel(c(k).SN_pot) == numel(c(k).SN_inv) && ~isempty(c(k).SN_inv)
        st.err_pot(k) = max(abs(c(k).SN_pot(:)' - c(k).SN_inv));
    end
end
fprintf('\n%d parameter sets; reference (inverse method): %d with more than one stable state somewhere in S, %d noncanonical\n', ...
        n, st.n_multistable, st.n_noncanonical);
fprintf('same switch name as the inverse method:  bifkit %d / %d (%.1f %%),  pseudo-potential %d / %d (%.1f %%)\n', ...
        sum(st.agree_bk), n, 100 * mean(st.agree_bk), sum(st.agree_pot), n, 100 * mean(st.agree_pot));
fprintf('  among the multistable sets:            bifkit %d / %d,  pseudo-potential %d / %d\n', ...
        sum(st.agree_bk & bist), sum(bist), sum(st.agree_pot & bist), sum(bist));
fprintf('  among the noncanonical sets:           bifkit %d / %d,  pseudo-potential %d / %d\n', ...
        sum(st.agree_bk & nonc(ni)), sum(nonc(ni)), sum(st.agree_pot & nonc(ni)), sum(nonc(ni)));
fprintf('fold locations (sets with the same name): bifkit max relative error %.1e;  pseudo-potential max absolute error %.3g (grid)\n', ...
        max([st.err_bk, 0]), max([st.err_pot, 0]));
% class counts
classes = unique([ni, nb, np]); classes = classes(~strcmp(classes, 'monostable') & ~strcmp(classes, ''));
cnt = zeros(numel(classes), 3);
for q = 1:numel(classes)
    cnt(q, :) = [sum(strcmp(ni, classes{q})), sum(strcmp(nb, classes{q})), sum(strcmp(np, classes{q}))];
end
[~, o] = sort(cnt(:, 1) + 0.01 * cnt(:, 2), 'descend'); classes = classes(o); cnt = cnt(o, :);
st.classes = classes; st.counts = cnt;
fprintf('\n%-26s %8s %8s %10s\n', 'switch', 'inverse', 'bifkit', 'potential');
for q = 1:numel(classes), fprintf('%-26s %8d %8d %10d\n', classes{q}, cnt(q, 1), cnt(q, 2), cnt(q, 3)); end
% misses and their causes
fprintf('\ndisagreements with the inverse method:\n');
fprintf('%6s  %-10s %-22s %-22s %s\n', 'sample', 'method', 'inverse', 'method', 'cause');
st.misses = struct('index', {}, 'method', {}, 'inverse', {}, 'name', {}, 'cause', {}, 'window', {});
for k = 1:n
    for meth = {'bifkit', 'potential'}
        if strcmp(meth{1}, 'bifkit'), nm = nb{k}; SN = c(k).SN_bk; tol = @(s) 1e-4 * s;
        else, nm = np{k}; SN = c(k).SN_pot(:)'; tol = @(s) 1 + 0.01 * s; end
        if strcmp(nm, ni{k}), continue; end
        [cause, w] = why(c(k).SN_inv, SN, tol, c(k).max_stable_inv, nm);
        if strcmp(meth{1}, 'potential')          % stable states beyond the B grid of the search?
            dg = ppm_diagnose(R.out.X(k, :), R.Srange);
            if dg.maxB_stable > dg.Bgrid_end
                cause = sprintf('stable state at B = %.0f, beyond the B grid (ends at %.0f); %s', ...
                                dg.maxB_stable, dg.Bgrid_end, cause);
            end
        end
        st.misses(end+1) = struct('index', c(k).index, 'method', meth{1}, 'inverse', ni{k}, 'name', nm, 'cause', cause, 'window', w);
        fprintf('%6d  %-10s %-22s %-22s %s\n', c(k).index, meth{1}, ni{k}, nm, cause);
    end
end
% timing
ti = [c.t_inv]; tb = [c.t_bk]; tp = [c.t_pot];
st.median_seconds = [median(ti), median(tb), median(tp)];
fprintf('\nmedian time per parameter set: inverse %.2f s, bifkit %.2f s, pseudo-potential %.2f s\n', st.median_seconds);
st.summed_seconds = sum(ti) + sum(tb) + sum(tp); st.wall_seconds = R.elapsed;
fprintf('summed time of all samples and methods: %.0f s; wall clock: %.0f s; ratio %.2f', ...
        st.summed_seconds, R.elapsed, st.summed_seconds / R.elapsed);
if isfield(R, 'n_blocks'), fprintf(' (%d blocks)', R.n_blocks); end
fprintf('\n');
% figures
if numel(classes) > 0
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.6 4.2]);
    show = min(numel(classes), 16);
    hb = barh(cnt(show:-1:1, :), 'grouped'); set(hb, 'EdgeColor', 'none');
    set(gca, 'YTick', 1:show, 'YTickLabel', classes(show:-1:1), 'TickLabelInterpreter', 'none', 'FontSize', 12);
    legend({'inverse (exact)', 'BIFKIT', 'pseudo-potential'}, 'Location', 'southeast');
    xt = get(gca, 'XTick'); set(gca, 'XTick', unique(round(xt)));      % whole numbers: the bars are counts
    xlabel('number of parameter sets'); title(sprintf('switch types in %d LHS parameter sets (monostable omitted)', n));
    if ~isempty(figdir), bk_savefig(gcf, figdir, 'classes'); end
end
sel = find(nonc(ni)); sel = sel(1:min(12, numel(sel)));
if ~isempty(sel)
    % as many panels as parameter sets shown: up to 4 in a row, no empty rows or columns
    nc = min(4, numel(sel)); nr = ceil(numel(sel) / nc); zoom = 1.0; if nc < 4, zoom = 1.5; end
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 2.75 * nc * zoom, 2.4 * nr * zoom]);
    for q = 1:numel(sel)
        k = sel(q); s = R.out.samples(k);
        subplot(nr, nc, q); hold on
        for b = s.branches(:)'
            y = b.x(:, end); lam = b.lam;          % B is the last state of the model
            stb = b.stable(:) & b.physical(:);
            % the dashed piece starts at the last stable point, so the two line styles join without a gap
            uns = ~stb;
            uns(1:end-1) = uns(1:end-1) | ~stb(2:end); uns(2:end) = uns(2:end) | ~stb(1:end-1);
            ys = y; ys(~stb) = NaN; yu = y; yu(~uns) = NaN;
            % the names of the two line styles go to the legend below the figure (colours of bk_plot)
            plot(lam, yu, '--', 'Color', [0.85 0.1 0.1], 'LineWidth', 1.5, 'DisplayName', 'unstable or non-physical steady state');
            plot(lam, ys, '-', 'Color', [0 0.447 0.741], 'LineWidth', 2.25, 'DisplayName', 'stable steady state');
        end
        set(gca, 'XScale', 'log', 'FontSize', 11); xlim(R.Srange); box on
        % a label at every second decade: readable in a small panel
        set(gca, 'XTick', 10 .^ (ceil(log10(R.Srange(1)) - 1e-9):2:floor(log10(R.Srange(2)) + 1e-9)));
        mk = ''; if ~strcmp(nb{k}, ni{k}), mk = ' (bifkit differs)'; end
        title(sprintf('#%d %s%s', c(k).index, ni{k}, mk), 'Interpreter', 'none', 'FontSize', 11);
        if q + nc > numel(sel), xlabel('S'); end       % the lowest panel of every column
        if mod(q, nc) == 1 || nc == 1, ylabel('B'); end
    end
    if ~isempty(figdir), bk_savefig(gcf, figdir, 'gallery'); end
end
end

function [cause, w] = why(SNi, SNm, tol, ms, nm)
w = NaN;
if strcmp(nm, '') , cause = 'error'; return; end
if ms >= 3 || strcmp(nm, 'tristable'), cause = 'narrow tristable window'; return; end
miss = []; extra = [];
for s = SNi, if isempty(SNm) || min(abs(SNm - s)) > tol(s), miss(end+1) = s; end, end %#ok<AGROW>
for s = SNm, if isempty(SNi) || min(abs(SNi - s)) > tol(s), extra(end+1) = s; end, end %#ok<AGROW>
if ~isempty(miss)
    others = @(s) SNi(abs(SNi - s) > 0);
    ws = arrayfun(@(s) min([abs(others(s) - s), inf]), miss);
    w = min(ws);
    cause = sprintf('%d fold(s) missed (window width %.3g in S)', numel(miss), w);
elseif ~isempty(extra)
    cause = sprintf('%d extra fold(s) at S = %s', numel(extra), mat2str(extra, 4));
else
    cause = 'same folds, different jump pattern';
end
end
