function ax = bk_plot_cycles(res, cy, var, varargin)
%BK_PLOT_CYCLES  Min and max of var over each periodic orbit (solid: stable cycles, dotted:
%   unstable, thin grey dotted: non-physical cycles, where some state of the orbit breaks a
%   constraint of the model), shaded band for stable oscillations, diamonds at folds of cycles
%   (LPC), orange stars at period doubling (PD), purple hexagons at Neimark-Sacker (NS) points; the
%   markers are drawn on the curve of the maxima.
%   bk_plot_cycles(res, cy, var, 'ax', ax, 'color', [r g b], 'fill', true, 'show_nonphysical', true)
%   The graphics are hidden from automatic legends; they carry a Tag ('bk:cycle_stable', ...), so
%   that bk_style_legend lists the styles that appear.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('ax', [], 'color', [0.13 0.55 0.13], 'fill', true, 'show_nonphysical', true), varargin{:});
if isempty(o.ax), ax = gca; else, ax = o.ax; end
hold(ax, 'on');
k = find(strcmp(res.model.var_names, bkx_key(res.model, var)), 1);
if isempty(k), error('bifkit:cycles', 'limit-cycle envelopes are available for state variables'); end
if isempty(cy.lam), return; end
lo = cy.xmin(:, k); hi = cy.xmax(:, k); st = logical(cy.stable(:));
ph = true(size(st));                                  % cycles without the information count as physical
if isfield(cy, 'physical') && numel(cy.physical) == numel(st), ph = logical(cy.physical(:)); end
cls = ones(size(st)); cls(st) = 0; cls(~ph) = 2;        % 0 stable, 1 unstable, 2 non-physical
lam_ = cy.lam(:);
% a segment whose ends differ in class is split inside it, so no piece is lost
L = lam_(1); YL = lo(1); YH = hi(1); K = cls(1);
for i = 2:numel(lam_)
    if cls(i) ~= cls(i-1)
        w = 0.5;                                        % at the bifurcation of cycles located there, else halfway
        for e = cy.events
            we = (e.lam - lam_(i-1)) / (lam_(i) - lam_(i-1));
            if lam_(i) ~= lam_(i-1) && we > 0 && we < 1, w = we; break; end
        end
        lm = lam_(i-1) + w * (lam_(i) - lam_(i-1)); yl = lo(i-1) + w * (lo(i) - lo(i-1)); yh = hi(i-1) + w * (hi(i) - hi(i-1));
        L = [L; lm; NaN; lm]; YL = [YL; yl; NaN; yl]; YH = [YH; yh; NaN; yh]; K = [K; cls(i-1); -1; cls(i)]; %#ok<AGROW>
    end
    L(end+1, 1) = lam_(i); YL(end+1, 1) = lo(i); YH(end+1, 1) = hi(i); K(end+1, 1) = cls(i); %#ok<AGROW>
end
if o.fill && any(K == 0)                                % band of the stable oscillation, as far as the solid curves
    segs = bkx_runs(K == 0);
    for s = 1:size(segs, 1)
        i = segs(s, 1):segs(s, 2);
        fill(ax, [L(i); flipud(L(i))], [YL(i); flipud(YH(i))], o.color, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
end
for arr = {YL, YH}
    Y = arr{1};
    y = Y; y(K ~= 0) = NaN; plot(ax, L, y, '-', 'Color', o.color, 'LineWidth', 3, 'HandleVisibility', 'off', 'Tag', 'bk:cycle_stable');
    y = Y; y(K ~= 1) = NaN; plot(ax, L, y, ':', 'Color', o.color, 'LineWidth', 2.25, 'HandleVisibility', 'off', 'Tag', 'bk:cycle_unstable');
    if o.show_nonphysical && any(K == 2)
        y = Y; y(K ~= 2) = NaN; plot(ax, L, y, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5, 'HandleVisibility', 'off', 'Tag', 'bk:cycle_nonphysical');
    end
end
for e = cy.events
    [~, je] = min(abs(lam_ - e.lam));
    if ~ph(je), continue; end                         % events on the non-physical part are not marked
    ye = hi(je);                                      % marker on the curve of the maxima
    switch e.kind
        case 'LPC', plot(ax, e.lam, ye, 'd', 'Color', o.color, 'MarkerFaceColor', 'w', 'MarkerSize', 8, 'HandleVisibility', 'off', 'Tag', 'bk:LPC');
        case 'PD',  plot(ax, e.lam, ye, 'p', 'Color', [0.9 0.5 0], 'MarkerFaceColor', [0.9 0.5 0], 'MarkerSize', 9, 'HandleVisibility', 'off', 'Tag', 'bk:PD');
        case 'NS',  plot(ax, e.lam, ye, 'h', 'Color', [0.5 0 0.7], 'MarkerFaceColor', [0.5 0 0.7], 'MarkerSize', 8, 'HandleVisibility', 'off', 'Tag', 'bk:NS');
    end
end
% widen the y-axis so that the whole cycle envelope inside the x-range is visible: 4 % of the new
% range is added once, and only on a side that had to be widened (no margin on a log axis)
ylm = ylim(ax); xlm = sort(xlim(ax));
v = [lo(lam_ >= xlm(1) & lam_ <= xlm(2)); hi(lam_ >= xlm(1) & lam_ <= xlm(2))];
v = v(isfinite(v));
islog = strcmp(get(ax, 'YScale'), 'log');
if islog, v = v(v > 0); end
if ~isempty(v)
    a = min(ylm(1), min(v)); b = max(ylm(2), max(v));
    if a < ylm(1) || b > ylm(2)
        pad = 0.04 * (b - a); if islog, pad = 0; end
        ylim(ax, [a - pad * (a < ylm(1)), b + pad * (b > ylm(2))]);
    end
end
try, bkx_pub_axes(gca); catch, end          % publication style
end
