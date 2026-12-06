function lg = bkx_shared_legend(fig, axs)
%BKX_SHARED_LEGEND  One legend for the whole figure, outside the axes and below them, so that it never
%   covers a curve (used by bk_savefig; as _shared_legend in bifkit.py).
%   lg = bkx_shared_legend(fig, axs)     axs: the panels of the figure, in the order they were made
%   Entries, each once: (1) the line styles and markers of bk_plot / bk_plot_cycles that appear in at least
%   one panel (bkx_style_key); (2) the entries of the legends the panels had; (3) in a panel without a
%   legend, the lines that were given a name (DisplayName). The legends of the panels are removed. The
%   figure is made taller by the height of the legend, so the panels keep their size (if the window cannot
%   grow, the panels are made lower instead and the room for the axis labels is kept). Calling it again
%   (a figure saved twice) first restores the figure. Returns [] when there is nothing to list.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
lg = [];
old = getappdata(fig, 'bk_shared_legend');             % made by an earlier call: undo it
if ~isempty(old)
    try
        if ishghandle(old.host), delete(old.host); end
        for i = 1:numel(old.ax)
            if ishghandle(old.ax(i)), set(old.ax(i), 'Position', old.pos(i, :)); end
        end
        u = get(fig, 'Units'); set(fig, 'Units', 'pixels'); set(fig, 'Position', old.figpos); set(fig, 'Units', u);
    catch
    end
    rmappdata(fig, 'bk_shared_legend');
end
key = bkx_style_key();
S = struct('name', {}, 'LineStyle', {}, 'Marker', {}, 'Color', {}, 'MarkerFaceColor', {}, 'MarkerEdgeColor', {}, ...
           'LineWidth', {}, 'MarkerSize', {});
% (1) styles of bk_plot / bk_plot_cycles with at least one point inside the limits of their panel
for k = 1:size(key, 1)
    first = []; cols = zeros(0, 3);
    for a = 1:numel(axs)
        xl = get(axs(a), 'XLim'); yl = get(axs(a), 'YLim');
        L = flipud(findall(axs(a), 'Type', 'line', 'Tag', key{k, 1}));
        for i = 1:numel(L)
            x = get(L(i), 'XData'); y = get(L(i), 'YData'); x = x(:); y = y(:);
            if numel(x) == numel(y) && any(isfinite(x) & isfinite(y) & x >= xl(1) & x <= xl(2) & y >= yl(1) & y <= yl(2))
                if isempty(first), first = L(i); end
                cols(end+1, :) = get(L(i), 'Color'); %#ok<AGROW>
            end
        end
    end
    if isempty(first), continue; end
    s = spec_of(first, key{k, 2});
    if size(unique(round(cols, 3), 'rows'), 1) > 1     % several colours (overlaid variables): neutral grey
        s.Color = [0.25 0.25 0.25];
        if isnumeric(s.MarkerFaceColor), s.MarkerFaceColor = s.Color; end
        if isnumeric(s.MarkerEdgeColor), s.MarkerEdgeColor = s.Color; end
    end
    S(end+1) = s; %#ok<AGROW>
end
% (2) entries of the legends of the panels, (3) named lines of panels without a legend
tex = false; oldlg = [];
for a = 1:numel(axs)
    L0 = get(axs(a), 'Legend');
    if ~isempty(L0) && ishghandle(L0)
        oldlg = [oldlg; L0]; %#ok<AGROW>
        names = get(L0, 'String'); if ischar(names), names = cellstr(names); end
        objs = [];
        try, objs = L0.PlotChildren; catch, end
        if isempty(objs) || numel(objs) ~= numel(names)      % no access to the entries: the named lines, in order
            objs = flipud(findobj(axs(a), '-not', 'DisplayName', '', '-not', 'Type', 'legend'));
            names = get(objs, {'DisplayName'});
        end
        tex = tex || strcmpi(get(L0, 'Interpreter'), 'tex');
        for i = 1:min(numel(names), numel(objs))
            if any(strcmp({S.name}, names{i})), continue; end
            S(end+1) = spec_of(objs(i), names{i}); %#ok<AGROW>
        end
    else
        L = flipud(findobj(axs(a), 'Type', 'line', '-not', 'DisplayName', ''));
        for i = 1:numel(L)
            nm = get(L(i), 'DisplayName');
            if any(strcmp({S.name}, nm)), continue; end
            S(end+1) = spec_of(L(i), nm); %#ok<AGROW>
        end
    end
end
if ~isempty(oldlg), delete(oldlg); end
if isempty(S), return; end
% the legend lives on an invisible axes at the bottom of the figure
ca = get(fig, 'CurrentAxes');
host = axes('Parent', fig, 'Units', 'normalized', 'Position', [0 0 1 1e-3], 'Visible', 'off', ...
            'HandleVisibility', 'off', 'HitTest', 'off', 'Tag', 'bk:legendhost');
hold(host, 'on');
n = numel(S); h = gobjects(1, n);
for i = 1:n
    h(i) = plot(host, NaN, NaN, 'LineStyle', S(i).LineStyle, 'Marker', S(i).Marker, 'Color', S(i).Color, ...
                'MarkerFaceColor', S(i).MarkerFaceColor, 'MarkerEdgeColor', S(i).MarkerEdgeColor, ...
                'LineWidth', S(i).LineWidth, 'MarkerSize', S(i).MarkerSize);
end
names = {S.name}; interp = 'none';
if tex, interp = 'tex'; end
lg = legend(host, h, names, 'Interpreter', interp, 'FontSize', 12, 'Box', 'on');
if ~isempty(ca) && ishghandle(ca), set(fig, 'CurrentAxes', ca); end   % gca stays the panel it was
u = get(fig, 'Units'); set(fig, 'Units', 'pixels'); fp = get(fig, 'Position'); set(fig, 'Units', u);
set(lg, 'Units', 'pixels');
for rows = 1:n                                           % as few rows as fit the width of the figure
    set(lg, 'NumColumns', ceil(n / rows)); drawnow;
    p = get(lg, 'Position');
    if p(3) <= 0.96 * fp(3) || ceil(n / rows) == 1, break; end
end
% room below the panels: the figure grows by the height of the legend, the panels keep their size
pad = 14;
ax = axs(:); ax = ax(ishghandle(ax)); pos = zeros(numel(ax), 4); keep = true(numel(ax), 1);
for i = 1:numel(ax)
    if ~strcmpi(get(ax(i), 'Units'), 'normalized') || ~isequal(get(ax(i), 'Parent'), fig), keep(i) = false; continue; end
    pos(i, :) = get(ax(i), 'Position');
end
ax = ax(keep); pos = pos(keep, :);
low = 0;                                                 % pixels by which an axis label reaches below the figure
for i = 1:numel(ax)
    ti = get(ax(i), 'TightInset');                       % room taken by the tick labels and axis labels
    low = max(low, (ti(2) - pos(i, 2)) * fp(4) + 4);
end
pad = pad + low;                                         % a label of two lines stays clear of the legend
setappdata(fig, 'bk_shared_legend', struct('host', host, 'ax', ax, 'pos', pos, 'figpos', fp));
set(fig, 'Units', 'pixels'); set(fig, 'Position', [fp(1), fp(2), fp(3), fp(4) + p(4) + pad]); drawnow;
fq = get(fig, 'Position');
for w = 1:20                                             % on some displays the window grows a moment later
    if fq(4) >= fp(4) + p(4) + pad - 1, break; end
    pause(0.05); drawnow; fq = get(fig, 'Position');
end
set(fig, 'Units', u);
% the room in pixels below and above each panel is kept; if the window did not grow, the panels get lower
for i = 1:numel(ax)
    q = pos(i, :);
    bot = p(4) + pad + q(2) * fp(4);
    top = fq(4) - (1 - q(2) - q(4)) * fp(4);
    if top - bot < 0.3 * q(4) * fp(4), top = bot + 0.3 * q(4) * fp(4); end
    set(ax(i), 'Position', [q(1), bot / fq(4), q(3), (top - bot) / fq(4)]);
end
set(lg, 'Position', [max((fq(3) - p(3)) / 2, 1), 5, p(3), p(4)]);
drawnow;
end

function s = spec_of(obj, name)
% line style, marker and colours of a plotted object, for its legend entry
s = struct('name', name, 'LineStyle', '-', 'Marker', 'none', 'Color', [0.25 0.25 0.25], 'MarkerFaceColor', 'none', ...
           'MarkerEdgeColor', 'auto', 'LineWidth', 2, 'MarkerSize', 8);
try
    if strcmpi(get(obj, 'Type'), 'line')
        s.LineStyle = get(obj, 'LineStyle'); s.Marker = get(obj, 'Marker'); s.Color = get(obj, 'Color');
        s.MarkerFaceColor = get(obj, 'MarkerFaceColor'); s.MarkerEdgeColor = get(obj, 'MarkerEdgeColor');
        s.LineWidth = get(obj, 'LineWidth'); s.MarkerSize = get(obj, 'MarkerSize');
    else                                                 % bars, patches, areas, scatter: a filled square
        c = [];
        for f = {'FaceColor', 'MarkerFaceColor', 'CData', 'Color'}
            try, v = get(obj, f{1}); catch, v = []; end
            if isnumeric(v) && isequal(size(v), [1 3]), c = v; break; end
        end
        if isempty(c), c = [0.5 0.5 0.5]; end
        s.LineStyle = 'none'; s.Marker = 's'; s.Color = c; s.MarkerFaceColor = c; s.MarkerEdgeColor = c; s.MarkerSize = 10;
        if strcmpi(get(obj, 'Type'), 'scatter'), s.Marker = get(obj, 'Marker'); end
    end
catch
end
end
