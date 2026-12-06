function [u, ok, it] = bkx_corrector(sys, up, t, maxit, tol)
%BKX_CORRECTOR  Newton on [G(u); t.(u - up)] = 0.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4, maxit = 12; end
if nargin < 5, tol = 1e-9; end
u = up(:); t = t(:)';
ok = false;
for it = 1:maxit
    g = bkx_G(sys, u); A = bkx_GJ(sys, u);
    if ~all(isfinite(g)) || ~all(isfinite(A(:))), return; end
    r = [g; t * (u - up)];
    if it > 1 && abs(r(end)) < 1e-10 && bkx_converged(sys, u, A, tol)
        ok = true; return
    end
    du = -([A; t] \ r);
    if ~all(isfinite(du)), return; end
    u = u + du;
    if norm(du) < 1e-13
        ok = bkx_converged(sys, u, [], tol * 10); return
    end
end
ok = bkx_converged(sys, u, [], tol);
end
