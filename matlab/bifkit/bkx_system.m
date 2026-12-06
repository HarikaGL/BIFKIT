function sys = bkx_system(num, typ, C, totals, loglam, lscale, positive, constraints, trow)
%BKX_SYSTEM  Scaled, conservation-reduced steady-state system G(u) = 0, u = (z; l):
%   x_i = s_i sinh(z_i);  lam = l*lscale (linear) or exp(l) (log).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
sys.num = num; sys.n = num.n;
sys.s = max(1e-3 * abs(typ(:)), 1e-12);
sys.typ = max(abs(typ(:)), 1e-12);
sys.C = C; sys.T0 = totals(:); sys.trow = trow; sys.m = size(C, 1);
sys.loglam = loglam; sys.lscale = lscale; sys.positive = positive;
sys.constraints = constraints;
if sys.m
    [~, ~, perm] = qr(C .* repmat(sys.typ', sys.m, 1), 0);   % column pivoting
    piv = perm(1:sys.m);
    sys.keep = setdiff(1:sys.n, piv);
    sys.cnorm = abs(C) * sys.typ;
    [Q, ~] = qr(C');
    sys.N = Q(:, sys.m+1:end);                             % orthonormal basis of ker C
else
    sys.keep = 1:sys.n; sys.cnorm = []; sys.N = eye(sys.n);
end
end
