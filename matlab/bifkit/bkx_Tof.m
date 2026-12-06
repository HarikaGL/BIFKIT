function T = bkx_Tof(sys, lam)
%BKX_TOF  Values of the conserved totals at the parameter value lam (a total that is the bifurcation
%   parameter takes the value lam).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
T = sys.T0;
if ~isempty(sys.trow), T(sys.trow) = lam; end
end
