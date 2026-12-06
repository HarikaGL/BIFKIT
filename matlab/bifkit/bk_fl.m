function g = bk_fl(num, x, lam)
%BK_FL  df/dlam (complex step in the bifurcation parameter).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
P = num.P; if ~num.jlam, g = zeros(num.n, 1); return; end
P(num.jlam) = lam;
h = 1e-30 * max(abs(lam), 1);
Pc = P; Pc(num.jlam) = lam + 1i * h;
try
    g = imag(num.F(real(x(:)), Pc)) / h;
catch
    g = nan(num.n, 1);
end
end
