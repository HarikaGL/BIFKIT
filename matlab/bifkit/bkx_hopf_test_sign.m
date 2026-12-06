function s = bkx_hopf_test_sign(ev)
%BKX_HOPF_TEST_SIGN  Sign of the Hopf test function psi_H = product of mu_i + mu_j over all pairs
%   i > j of eigenvalues (Kuznetsov, Elements of Applied Bifurcation Theory, 2nd ed., Sect. 10.2.2,
%   eq. (10.40)). psi_H is real and changes sign where a complex pair crosses the imaginary axis
%   (Hopf point) and where two real eigenvalues are mu and -mu (neutral saddle, not a Hopf point).
%   A fold does not change it. The sums that are not real come in complex-conjugate pairs with a
%   positive product, so the sign is the product of the signs of the real sums.
%   s = 1, -1, or 0 (not defined).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
ev = ev(:);
n = numel(ev);
if n < 2 || ~all(isfinite(ev)), s = 0; return; end
[i, j] = find(triu(true(n), 1));
sm = ev(i) + ev(j);
re = abs(imag(sm)) <= 1e-10 * max(1, max(abs(ev)));
if any(re), s = prod(sign(real(sm(re)))); else, s = 1; end
end
