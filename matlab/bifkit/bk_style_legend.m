function lg = bk_style_legend(ax, varargin)
%BK_STYLE_LEGEND  Legend that lists only the line styles and markers that appear on the axes (drawn by
%   bk_plot and bk_plot_cycles), followed by the lines that were given a name (DisplayName). A style
%   is listed only when at least one of its points lies inside the axis limits. Returns the legend, or
%   [] when there is nothing to list. As style_legend in bifkit.py, with the same texts.
%   lg = bk_style_legend(ax, 'Location', 'best')
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 1 || isempty(ax), ax = gca; end
o = bkx_opts(struct('Location', 'best'), varargin{:});
key = bkx_style_key();
xl = get(ax, 'XLim'); yl = get(ax, 'YLim');
named = findobj(ax, 'Type', 'line', '-not', 'DisplayName', '');   % lines with a name (visible handles only)
named = flipud(named(:));                                         % in the order they were drawn
washold = ishold(ax); hold(ax, 'on');
h = gobjects(1, 0); names = {};
for k = 1:size(key, 1)
    L = findall(ax, 'Type', 'line', 'Tag', key{k, 1});
    first = []; cols = zeros(0, 3);
    for i = 1:numel(L)
        x = get(L(i), 'XData'); y = get(L(i), 'YData'); x = x(:); y = y(:);
        if numel(x) == numel(y) && any(isfinite(x) & isfinite(y) & x >= xl(1) & x <= xl(2) & y >= yl(1) & y <= yl(2))
            if isempty(first), first = L(i); end
            cols(end+1, :) = get(L(i), 'Color'); %#ok<AGROW>
        end
    end
    if isempty(first), continue; end
    c = get(first, 'Color'); mf = get(first, 'MarkerFaceColor'); me = get(first, 'MarkerEdgeColor');
    if size(unique(round(cols, 3), 'rows'), 1) > 1               % several colours (overlaid variables): neutral grey
        c = [0.25 0.25 0.25];
        if isnumeric(mf), mf = c; end
        if isnumeric(me), me = c; end
    end
    h(end+1) = plot(ax, NaN, NaN, 'LineStyle', get(first, 'LineStyle'), 'Marker', get(first, 'Marker'), ...
                    'Color', c, 'MarkerFaceColor', mf, 'MarkerEdgeColor', me, 'LineWidth', get(first, 'LineWidth'), ...
                    'MarkerSize', get(first, 'MarkerSize'), 'HandleVisibility', 'off'); %#ok<AGROW>
    names{end+1} = key{k, 2}; %#ok<AGROW>
end
for i = 1:numel(named)
    nm = get(named(i), 'DisplayName');
    if ~any(strcmp(names, nm)), h(end+1) = named(i); names{end+1} = nm; end %#ok<AGROW>
end
if ~washold, hold(ax, 'off'); end
if isempty(h), lg = []; return; end
lg = legend(ax, h, names, 'Location', o.Location, 'Interpreter', 'none');
end
