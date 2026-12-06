function [L, Y, K] = bkx_split_reversal(L, Y, K)
%BKX_SPLIT_REVERSAL  Break a plotted curve where it turns back exactly on itself (used by bk_plot).
%   [L, Y, K] = bkx_split_reversal(L, Y, K)     L, Y: column vectors of the curve; K: class of every point
%   A branch can run out along a straight line and come back along the same line (for example the pair of
%   mirror-image states of a pitchfork, which have the same value of a symmetric output). Some MATLAB
%   graphics renderers draw a long spike at such a turning point, across the whole figure. Here the
%   curve is cut at the turning point: the point is repeated with a NaN in between, so the two legs are
%   drawn as separate lines. The picture is otherwise unchanged.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
n = numel(L);
if n < 3, return; end
% directions are compared roughly as they appear on the screen: each coordinate on the scale of the curve,
% and a curve that is flat (its values change by less than 5 % of their size) on the scale of its values
sx = max(max(L) - min(L), 0.05 * max(abs(L))); sy = max(max(Y) - min(Y), 0.05 * max(abs(Y)));
if ~(sx > 0), sx = 1; end
if ~(sy > 0), sy = 1; end
cut = false(n, 1);
a = []; ja = 0;                                          % the last segment of non-zero length and its end point
for j = 2:n
    b = [L(j) - L(j-1), Y(j) - Y(j-1)] ./ [sx, sy];
    if any(~isfinite(b)), a = []; continue; end          % a gap in the curve: start again
    nb = norm(b);
    if nb == 0, continue; end                            % a repeated point
    if ~isempty(a)
        na = norm(a);
        % opposite directions along the same line (within about one degree): cut at the turning point
        if dot(a, b) < 0 && abs(a(1) * b(2) - a(2) * b(1)) <= 0.02 * na * nb, cut(ja) = true; end
    end
    a = b; ja = j;
end
if ~any(cut), return; end
L2 = zeros(0, 1); Y2 = L2; K2 = L2;
for j = 1:n
    L2(end+1, 1) = L(j); Y2(end+1, 1) = Y(j); K2(end+1, 1) = K(j); %#ok<AGROW>
    if cut(j)
        L2 = [L2; NaN; L(j)]; Y2 = [Y2; NaN; Y(j)]; K2 = [K2; -1; K(j)]; %#ok<AGROW>
    end
end
L = L2; Y = Y2; K = K2;
end
