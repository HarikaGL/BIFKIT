function best = bkx_bisect(sys, ua, ub, same_as_a, iters)
%BKX_BISECT  Bisection on the curve between ua and ub; same_as_a(u, t) is true on ua's side.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 5, iters = 40; end
d = ub - ua;
if norm(d) == 0, best = []; return; end
dn = d / norm(d);
lo = 0; hi = 1; best = [];
for k = 1:iters
    s = 0.5 * (lo + hi);
    [u, ok] = bkx_corrector(sys, ua + s * d, dn);
    if ~ok
        if isempty(best), best = ua + 0.5 * d; end
        return
    end
    t = bkx_tangent(sys, u, dn);
    if ~all(isfinite(t)), return; end
    if same_as_a(u, t), lo = s; else, hi = s; end
    best = u;
    if (hi - lo) * norm(d) < 1e-11, break; end
end
end
