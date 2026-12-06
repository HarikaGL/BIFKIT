function ax = bk_plot(res, var, varargin)
%BK_PLOT  Bifurcation diagram of one variable/definition/aux output: stable solid, unstable dashed,
%   non-physical dotted grey; LP black dots, HB magenta squares, BP green triangles.
%   bk_plot(res, 'y', 'ax', ax, 'logx', false, 'logy', false, 'show_events', true,
%           'show_nonphysical', true, 'xlim', [], 'ylim', [], 'title', '', 'color', [], 'label', '',
%           'legend', false)   legend: true adds a legend of the line styles and event markers that
%   appear (bk_style_legend). title: optional; none by default (the file name identifies a figure).
%   show_nonphysical: true (default) draws the non-physical part of every branch that also has a
%   physical part; a branch that is non-physical everywhere is not drawn (such branches are found from
%   chance starting points, and the search is complete for the physical states only); 'all' draws
%   these branches too; false draws no non-physical state (as show_nonphysical in bifkit.py).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('ax', [], 'logx', false, 'logy', false, 'show_events', true, ...
    'show_nonphysical', true, 'xlim', [], 'ylim', [], 'title', '', 'color', [], 'label', '', 'legend', false), varargin{:});
if nargin < 2 || isempty(var), var = res.model.var_names{end}; end
if isempty(o.ax), figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.8333 4.375]); ax = gca; else, ax = o.ax; end
hold(ax, 'on');
cs = [0 0.447 0.741]; cu = [0.85 0.1 0.1];
if ~isempty(o.color), cs = o.color; cu = o.color; end
show_all = ischar(o.show_nonphysical) || isstring(o.show_nonphysical);     % 'all'
if show_all, o.show_nonphysical = true; end
hidden = false(1, numel(res.branches));                 % branches that are non-physical everywhere
for kb = 1:numel(res.branches)
    b = res.branches(kb);
    if ~show_all && ~any(b.physical), hidden(kb) = true; continue; end
    y = bk_output(res.num, var, b.x, b.lam);
    cls = ones(size(y)); cls(~b.stable) = 1; cls(b.stable) = 0; cls(~b.physical) = 2;
    L = b.lam(1); Y = y(1); K = cls(1);
    for i = 2:numel(y)
        if cls(i) ~= cls(i-1)
            % the change is drawn at the bifurcation point (LP, HB, BP) that lies within the segment,
            % where the stability changes; otherwise at the midpoint of the segment
            lm = 0.5 * (b.lam(i) + b.lam(i-1)); ym = 0.5 * (y(i) + y(i-1));
            if cls(i) ~= 2 && cls(i-1) ~= 2
                p0 = [b.lam(i-1), b.x(i-1, :)]; p1 = [b.lam(i), b.x(i, :)];
                seg = norm(p1 - p0); best = Inf;
                for e = res.events
                    pe = [e.lam, e.x(:)'];
                    d0 = norm(pe - p0); d1 = norm(pe - p1);
                    if max(d0, d1) <= seg && d0 + d1 < best
                        best = d0 + d1;
                        lm = e.lam; ym = bk_output(res.num, var, e.x, e.lam);
                    end
                end
            end
            L = [L; lm; NaN; lm]; Y = [Y; ym; NaN; ym]; K = [K; cls(i-1); -1; cls(i)]; %#ok<AGROW>
        end
        L = [L; b.lam(i)]; Y = [Y; y(i)]; K = [K; cls(i)]; %#ok<AGROW>
    end
    [L, Y, K] = bkx_split_reversal(L, Y, K);              % no spike where a branch turns back on itself
    yy = Y; yy(K ~= 0) = NaN; plot(ax, L, yy, '-', 'Color', cs, 'LineWidth', 3, 'Tag', 'bk:stable');
    yy = Y; yy(K ~= 1) = NaN; plot(ax, L, yy, '--', 'Color', cu, 'LineWidth', 2.25, 'Tag', 'bk:unstable');
    if o.show_nonphysical
        yy = Y; yy(K ~= 2) = NaN; plot(ax, L, yy, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5, 'Tag', 'bk:nonphysical');
    end
end
if o.show_events
    for e = res.events
        if ~o.show_nonphysical && ~bkx_physical(res.sys, e.x', e.lam), continue; end
        if e.branch >= 1 && e.branch <= numel(hidden) && hidden(e.branch), continue; end
        yv = bk_output(res.num, var, e.x, e.lam);
        switch e.kind
            case 'LP', plot(ax, e.lam, yv, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'Tag', 'bk:LP');
            case 'HB', plot(ax, e.lam, yv, 's', 'Color', 'm', 'MarkerFaceColor', 'm', 'MarkerSize', 8, 'Tag', 'bk:HB');
            case 'BP', plot(ax, e.lam, yv, '^', 'Color', [0 0.6 0], 'MarkerFaceColor', [0 0.6 0], 'MarkerSize', 8, 'Tag', 'bk:BP');
        end
    end
end
hb = findobj(ax, 'Tag', 'bk:BP');                        % above an LP dot at the same point (pitchfork)
if ~isempty(hb), uistack(hb, 'top'); end
if o.logx, set(ax, 'XScale', 'log'); end
if o.logy, set(ax, 'YScale', 'log'); end
lo = res.lam_range(1); hi = res.lam_range(2);
if isempty(o.xlim), xlim(ax, [lo hi]); else, xlim(ax, o.xlim); end
if ~isempty(o.ylim)
    ylim(ax, o.ylim);
elseif ~o.logy
    v = [];
    for b = res.branches
        y = bk_output(res.num, var, b.x, b.lam);
        m = b.physical & b.lam >= lo & b.lam <= hi; v = [v; y(m)]; %#ok<AGROW>
    end
    if ~isempty(v)
        a = min(v); c = max(v); pad = max([0.06 * (c - a), 0.05 * max(abs([a c])), 1e-12]);
        ylim(ax, [a - pad, c + pad]);
    end
end
if ~isempty(o.label), plot(ax, NaN, NaN, '-', 'Color', cs, 'LineWidth', 3, 'DisplayName', o.label); end
xlabel(ax, res.lam_name, 'Interpreter', 'none'); ylabel(ax, var, 'Interpreter', 'none');
if ~isempty(o.title), title(ax, o.title, 'Interpreter', 'none'); end     % no title unless one is given
box(ax, 'on');
bkx_pub_axes(ax);                         % publication style (thick box and lines, bold fonts)
if o.legend, bk_style_legend(ax); end     % only the styles and markers that appear
end
