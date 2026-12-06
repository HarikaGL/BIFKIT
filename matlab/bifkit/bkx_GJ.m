function A = bkx_GJ(sys, u)
%BKX_GJ  Jacobian matrix of bkx_G with respect to u = [z; l].
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
z = u(1:end-1); l = u(end);
x = bkx_xof(sys, z); lam = bkx_lamof(sys, l);
c = sqrt(sys.s.^2 + x.^2);
fv = bk_f(sys.num, x, lam);
J = bk_J(sys.num, x, lam);
Jz = J .* (c' ./ c) - diag(fv .* x ./ c.^2);
if sys.loglam, dl = exp(l); else, dl = sys.lscale; end
Jl = (bk_fl(sys.num, x, lam) * dl) ./ c;
A = [Jz, Jl];
A = A(sys.keep, :);
if sys.m
    dT = zeros(sys.m, 1);
    if ~isempty(sys.trow), dT(sys.trow) = -dl / sys.cnorm(sys.trow); end
    A = [A; (sys.C .* c') ./ sys.cnorm, dT];
end
end
