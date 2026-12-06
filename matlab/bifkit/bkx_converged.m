function ok = bkx_converged(sys, u, A, tol)
%BKX_CONVERGED  True when u solves the steady-state equations G(u) = 0 within the tolerance tol (default 1e-9).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4, tol = 1e-9; end
ok = false;
if ~all(isfinite(u)), return; end
g = bkx_G(sys, u);
if isempty(A), A = bkx_GJ(sys, u); end
if ~all(isfinite(g)) || ~all(isfinite(A(:))), return; end
r = max(abs(g) ./ (sum(abs(A(:, 1:end-1)), 2) + 1e-300));
a = max(abs(g));
% a < 1: the residual itself must be small, not only relative to the Jacobian (next to a pole,
% such as p = -1 in p/(1 + p), f and J both blow up and r alone would accept the point)
ok = isfinite(r) && (r < tol || a < 1e-13) && a < 1;
end
