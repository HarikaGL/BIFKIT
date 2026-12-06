function J = bk_J(num, x, lam)
%BK_J  Jacobian df/dx by complex-step differentiation (exact to round-off for analytic f).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
P = num.P; if num.jlam && ~isempty(lam), P(num.jlam) = lam; end
x = real(x(:)); n = num.n;
h = 1e-30 * max(abs(x), 1);
try
    Fc = num.F(x(:, ones(1, n)) + 1i * full(diag(h)), P);
    J = imag(Fc) ./ h';
catch
    J = nan(n);
end
end
