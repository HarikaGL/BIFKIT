function best = bkx_hopf_refine(sys, ua, ub, ue, iters)
%BKX_HOPF_REFINE  Hopf point refined to Re mu = 0 of the complex pair nearest the imaginary axis
%   (the same as _hopf_refine in bifkit.py).
%   The bisection before it stops where the count of eigenvalues with Re mu > 1e-10 max(1, max |mu|)
%   changes, so Re mu of the pair there equals that threshold, not 0; when Re mu changes slowly along
%   the branch this moves the Hopf point (HSP90: relative 3e-5). Here Re mu of the pair is driven to 0
%   by regula falsi (Illinois) on the same curve between ua and ub. ue is returned unchanged when the
%   pair does not change sign between ua and ub or a corrector step fails.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 5, iters = 30; end
best = ue;
ua = ua(:); ub = ub(:); ue = ue(:);
d = ub - ua; dd = d' * d;
if dd == 0, return; end
dn = d / sqrt(dd);
s0 = min(max((ue - ua)' * d / dd, 0), 1);
a = 0; b = 1;
ga = g(a); gb = g(b); ge = g(s0);
if ~(isfinite(ga) && isfinite(gb) && isfinite(ge)) || ga * gb >= 0, return; end
gbest = abs(ge);
if s0 > 0 && s0 < 1                                % start from the bracket the bisection found
    if sign(ge) == sign(ga), a = s0; ga = ge; else, b = s0; gb = ge; end
end
for it = 1:iters
    sv = (a * gb - b * ga) / (gb - ga);
    [gs, u] = g(sv);
    if ~isfinite(gs), break; end
    if abs(gs) < gbest, best = u; gbest = abs(gs); end
    if gs == 0 || abs(b - a) * sqrt(dd) < 1e-14, break; end
    if gs * gb < 0
        a = b; ga = gb;
    else
        ga = 0.5 * ga;
    end
    b = sv; gb = gs;
    if abs(gs) <= 1e-13 * max([1, abs(ga), abs(gb)]), break; end
end

    function [r, u] = g(sv)
        if sv <= 0
            u = ua; ok = true;
        elseif sv >= 1
            u = ub; ok = true;
        else
            [u, ok] = bkx_corrector(sys, ua + sv * d, dn);
        end
        r = NaN;
        if ~ok, return; end
        ev = bkx_stability(sys, bkx_xof(sys, u(1:end-1)), bkx_lamof(sys, u(end)));
        if isempty(ev) || ~all(isfinite(ev)), return; end
        c = ev(imag(ev) > 1e-10 * max(1, max(abs(ev))));
        if ~isempty(c)
            [~, kk] = min(abs(real(c))); r = real(c(kk));
        end
    end
end
