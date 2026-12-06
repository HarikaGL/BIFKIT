function ue = bkx_bisect_bp(sys, ua, ub, ta, tb, iters)
%BKX_BISECT_BP  Branch point between ua and ub (the same as _bisect_bp in bifkit.py):
%   bisection on the sign of det [GJ(u); t(u)'].
%   Near a branch point the corrector can land on the branch that crosses this one, and close to the
%   point itself it fails because [GJ; t'] is singular there. Both stopped the old bisection early or
%   on the wrong branch (MAPK set 242: 0.4 in ATOT off). Here a corrected point counts only if its
%   tangent stays along the chord (|t . d| >= 0.7), and the zero of the determinant is interpolated
%   linearly between the last points on either side.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 6, iters = 40; end
ue = [];
ua = ua(:); ub = ub(:); ta = ta(:); tb = tb(:);
d = ub - ua; L = norm(d);
if L == 0, return; end
dn = d / L;
va = det([bkx_GJ(sys, ua); ta']); vb = det([bkx_GJ(sys, ub); tb']);
if ~(isfinite(va) && isfinite(vb)) || sign(va) * sign(vb) >= 0, return; end
sa = sign(va); sc = max(abs(va), abs(vb)); va = va / sc; vb = vb / sc;
lo = 0; hi = 1; ulo = ua; uhi = ub;
for k = 1:iters
    s = 0.5 * (lo + hi);
    [u, ok] = bkx_corrector(sys, ua + s * d, dn);
    if ~ok, break; end
    t = bkx_tangent(sys, u, dn);
    if ~all(isfinite(t)) || abs(t' * dn) < 0.7, break; end   % corrector reached the crossing branch
    v = det([bkx_GJ(sys, u); t']) / sc;
    if ~isfinite(v), break; end
    if v == 0, ue = u; return; end
    if sign(v) == sa
        lo = s; ulo = u; va = v;
    else
        hi = s; uhi = u; vb = v;
    end
    if (hi - lo) * L < 1e-11, break; end
end
if va ~= vb, w = va / (va - vb); else, w = 0.5; end
ue = ulo + min(max(w, 0), 1) * (uhi - ulo);
end
