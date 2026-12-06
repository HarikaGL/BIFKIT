function nfix = bkx_fix_reversals(fig)
%BKX_FIX_REVERSALS  Break every plotted line of a figure where it turns straight back on itself (used
%   by bk_savefig just before the file is written).
%   nfix = bkx_fix_reversals(fig)      nfix: number of lines that were changed
%   Some MATLAB graphics renderers (software rendering on a computer without a graphics card) draw a
%   line from such a turning point to the edge of the figure, across all panels. Examples: a branch on
%   which the plotted quantity stays constant and that runs out and back in the parameter; the envelope
%   of a limit-cycle branch that turns back at its end. The line is cut at the turning point: the point
%   is repeated with a NaN in between, so the two legs are drawn as separate lines and the picture is
%   otherwise unchanged. The directions are compared as they appear on the screen (with the final axis
%   limits and logarithmic axes taken into account), which bk_plot cannot know when it draws a curve.
%   The points of the line that lie within a pixel of the turning point are left out (they cannot be seen).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
nfix = 0;
tiny = 2e-4;                                          % of the axis width or height: less than a pixel of the saved figure
axs = findall(fig, 'Type', 'axes');
for a = 1:numel(axs)
    ax = axs(a);
    xl = get(ax, 'XLim'); yl = get(ax, 'YLim');
    lx = strcmp(get(ax, 'XScale'), 'log'); ly = strcmp(get(ax, 'YScale'), 'log');
    if lx, xl = log10(max(xl, realmin)); end
    if ly, yl = log10(max(yl, realmin)); end
    L = findall(ax, 'Type', 'line');
    for q = 1:numel(L)
        if strcmp(get(L(q), 'LineStyle'), 'none') || ~isempty(get(L(q), 'ZData')), continue; end
        x = get(L(q), 'XData'); y = get(L(q), 'YData'); n = numel(x);
        if n < 3 || numel(y) ~= n, continue; end
        x = double(x(:)); y = double(y(:)); u = x; v = y;
        if lx, u(u <= 0) = NaN; u = log10(u); end
        if ly, v(v <= 0) = NaN; v = log10(v); end
        u = (u - xl(1)) / max(diff(xl), realmin); v = (v - yl(1)) / max(diff(yl), realmin);
        % Points closer to each other than a pixel of the saved figure count as one place: a turning point
        % is often followed by a very short segment in another direction, which splits the turn into two
        % smaller ones. p: the last step longer than a pixel; ja: the point where it ended.
        cut = false(n, 1); drop = false(n, 1); p = []; ja = 0;
        for j = 1:n
            if ~isfinite(u(j)) || ~isfinite(v(j)), p = []; ja = 0; continue; end   % a gap in the line: start again
            if ja == 0, ja = j; continue; end
            s = [u(j) - u(ja), v(j) - v(ja)]; ns = norm(s);
            if ns < tiny, continue; end                      % still at the same place
            if ~isempty(p) && dot(p, s) < -0.98 * norm(p) * ns   % within about 11 degrees of a full reversal
                cut(ja) = true; drop(ja+1:j-1) = true;       % the points at the turning place are not drawn twice
            end
            p = s; ja = j;
        end
        if ~any(cut), continue; end
        x2 = zeros(0, 1); y2 = x2;
        for j = 1:n
            if drop(j), continue; end
            x2(end+1, 1) = x(j); y2(end+1, 1) = y(j); %#ok<AGROW>
            if cut(j), x2 = [x2; NaN; x(j)]; y2 = [y2; NaN; y(j)]; end %#ok<AGROW>
        end
        set(L(q), 'XData', x2, 'YData', y2);
        nfix = nfix + 1;
    end
end
end
