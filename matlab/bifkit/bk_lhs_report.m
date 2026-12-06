function bk_lhs_report(out, varargin)
%BK_LHS_REPORT  Figures for an LHS classification: class frequencies, how often each codim-1 type
%   occurs, a scatter of two sampled parameters coloured by class, and the Hopf amplitude
%   envelopes (min/max of amplitude_var) of all samples with oscillations. The fourth panel is left out
%   when no sample has a branch of limit cycles. More than seven classes: the colours repeat with
%   another marker (circle, square, triangle, diamond), so every class has its own sign.
%   bk_lhs_report(out, 'pair', [1 2], 'title', 'text')   title above the four panels (as lhs_report
%   in bifkit.py; the publication style is applied to all four panels).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('pair', [1 2], 'top', 10, 'max_envelopes', 50, 'title', ''), varargin{:});
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 13.5 8.3]);
ax1 = subplot(2, 2, 1);
k = min(o.top, numel(out.classes));
barh(flipud(out.class_counts(1:k)), 'EdgeColor', 'none');
set(gca, 'YTick', 1:k, 'YTickLabel', strrep(flipud(out.classes(1:k)), '_', '-'));
xlabel(sprintf('number of samples in the class (%d samples in total)', numel(out.label))); title(sprintf('classes (%d samples)', numel(out.label)));
ax2 = subplot(2, 2, 2);
nt = numel(out.types);
barh(fliplr(sum(out.counts > 0, 1)), 'EdgeColor', 'none');                 % horizontal: the type names stay legible
set(gca, 'YTick', 1:nt, 'YTickLabel', strrep(fliplr(out.types), '_', '-'));
xlabel('number of samples with the bifurcation'); title('codimension-1 bifurcations found');
ax3 = subplot(2, 2, 3); hold on;
[u, ~, j] = unique(out.label);
cm = lines(numel(u)); mk = {'o', 's', '^', 'd'};   % seven colours, then the next marker
a = min(o.pair(1), size(out.X, 2)); b = min(o.pair(min(2, end)), size(out.X, 2));
one = (a == b);                      % one sampled parameter only: it is drawn against the sample number
if one, Yb = double(out.index(:)); else, Yb = out.X(:, b); end
for c = 1:numel(u)
    s = j == c;
    plot(out.X(s, a), Yb(s), mk{mod(floor((c - 1) / 7), 4) + 1}, 'MarkerSize', 8, 'MarkerFaceColor', cm(c, :), 'MarkerEdgeColor', 'none', 'DisplayName', strrep(u{c}, '_', '-'));
end
if out.log(a), set(gca, 'XScale', 'log'); end
if ~one && out.log(b), set(gca, 'YScale', 'log'); end
xlabel(out.names{a}, 'Interpreter', 'none');
if one, ylabel('sample number'); else, ylabel(out.names{b}, 'Interpreter', 'none'); end
legend('Location', 'bestoutside'); box on; title('samples by class');
ax4 = subplot(2, 2, 4); hold on;
cnt = 0; named = [false false];                      % legend entry given: stable, unstable limit cycle
for i = 1:numel(out.samples)
    for A = out.samples(i).amplitude
        st = A.stable;
        y = A.xmax; y(~st) = NaN; h1 = plot(A.lam, y, '-', 'Color', [0.45 0.72 0.45]);
        y = A.xmin; y(~st) = NaN; h2 = plot(A.lam, y, '-', 'Color', [0.45 0.72 0.45]);
        y = A.xmax; y(st) = NaN; h3 = plot(A.lam, y, ':', 'Color', [0.8 0.3 0.1]);
        y = A.xmin; y(st) = NaN; h4 = plot(A.lam, y, ':', 'Color', [0.8 0.3 0.1]);
        set([h1 h2 h3 h4], 'HandleVisibility', 'off');   % one legend entry for each style that appears
        if any(st) && ~named(1), set(h1, 'HandleVisibility', 'on', 'DisplayName', 'stable limit cycle'); named(1) = true; end
        if any(~st) && ~named(2), set(h3, 'HandleVisibility', 'on', 'DisplayName', 'unstable limit cycle'); named(2) = true; end
        cnt = cnt + 1;
        if cnt >= o.max_envelopes, break; end
    end
    if cnt >= o.max_envelopes, break; end
end
xlabel(out.parameter, 'Interpreter', 'none');
av = 'the variable'; if isfield(out, 'amplitude_var') && ~isempty(out.amplitude_var), av = out.amplitude_var; end
ylabel(sprintf('min, max of %s over the limit cycle', av), 'Interpreter', 'none');
title(sprintf('limit-cycle amplitude (%d branches; solid stable, dotted unstable)', cnt)); box on;
axl = [ax1 ax2 ax3 ax4];
if cnt == 0, delete(ax4); axl = [ax1 ax2 ax3]; end      % no limit cycles in any sample: no empty panel
for a = axl, try, bkx_pub_axes(a); catch, end, end   % publication style on every panel
if ~isempty(o.title), sgtitle(o.title); end
end
