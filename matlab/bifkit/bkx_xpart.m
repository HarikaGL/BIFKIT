function xp = bkx_xpart(sys, lam)
%BKX_XPART  Minimum-norm point of the conservation manifold {C x = T(lam)}.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if ~sys.m, xp = zeros(sys.n, 1); return; end
xp = sys.C' * ((sys.C * sys.C') \ bkx_Tof(sys, lam));
end
