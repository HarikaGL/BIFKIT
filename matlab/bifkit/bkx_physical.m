function ok = bkx_physical(sys, x, lam, tol)
%BKX_PHYSICAL  True when the state x satisfies the constraints of the model at parameter value lam.
%   ok = bkx_physical(sys, x, lam)        steady states (solved to machine accuracy): no tolerance
%   ok = bkx_physical(sys, x, lam, tol)   states obtained by numerical integration (simulations, limit
%   cycles), tested with tol = 1e-6: a value may be negative by tol times the typical size of the
%   states, which is well above the integration error and well below a truly negative concentration.
%   The same test as _System.physical in bifkit.py.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4, tol = 0; end
ok = true;
if sys.positive && any(x(:) < -max(1e-9, tol) * sys.typ), ok = false; return; end
slack = tol * max(sys.typ);
for k = 1:numel(sys.constraints)
    P = sys.num.P; if sys.num.jlam, P(sys.num.jlam) = lam; end
    if real(sys.constraints{k}(x(:), P)) < -slack, ok = false; return; end
end
end
