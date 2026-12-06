function ev = bkx_stability(sys, x, lam)
%BKX_STABILITY  Eigenvalues of the Jacobian on the conservation manifold.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
J = bk_J(sys.num, x, lam);
if sys.m, J = sys.N' * J * sys.N; end
if all(isfinite(J(:))), ev = eig(J); else, ev = nan(size(J, 1), 1); end
end
