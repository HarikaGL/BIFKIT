function g = bkx_G(sys, u)
%BKX_G  Scaled steady-state equations G(u) = 0 of the continuation, u = [z; l] (scaled state and
%   parameter); with conservation laws the dependent equations are replaced by the totals.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
z = u(1:end-1); l = u(end);
x = bkx_xof(sys, z); lam = bkx_lamof(sys, l);
c = sqrt(sys.s.^2 + x.^2);
F = bk_f(sys.num, x, lam) ./ c;
g = F(sys.keep);
if sys.m
    g = [g; (sys.C * x - bkx_Tof(sys, lam)) ./ sys.cnorm];
end
end
