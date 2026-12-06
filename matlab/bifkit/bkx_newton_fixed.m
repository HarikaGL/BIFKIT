function z = bkx_newton_fixed(sys, z0, l, roots, maxit, tol, p, sigma)
%BKX_NEWTON_FIXED  Damped, optionally deflated (Farrell et al. 2015) Newton in z at fixed l.
%   Returns [] on failure or when it converges to one of the known roots.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4, roots = {}; end
if nargin < 5, maxit = 60; end
if nargin < 6, tol = 1e-9; end
if nargin < 7, p = 2.0; end
if nargin < 8, sigma = 1.0; end
z = z0(:);
for it = 1:maxit
    u = [z; l];
    g = bkx_G(sys, u);
    AA = bkx_GJ(sys, u); A = AA(:, 1:end-1);
    if ~all(isfinite(g)) || ~all(isfinite(A(:))), z = []; return; end
    if bkx_converged(sys, u, [A, zeros(size(A, 1), 1)], tol)
        for r = 1:numel(roots)
            if norm(z - roots{r}) < 1e-6, z = []; return; end
        end
        return
    end
    d = -(A \ g);
    if ~all(isfinite(d)), d = -pinv(A) * g; end
    if ~isempty(roots)
        gl = zeros(size(z));
        for r = 1:numel(roots)
            e = z - roots{r}; nr = norm(e) + 1e-300;
            mk = nr^(-p) + sigma;
            gl = gl + (-p * nr^(-p - 2) * e) / mk;
        end
        den = 1 - gl' * d;
        if abs(den) > 1e-12, d = d / den; end
    end
    nd = norm(d, inf);
    if nd > 3, d = d * 3 / nd; end
    z = z + d;
end
z = [];
end
