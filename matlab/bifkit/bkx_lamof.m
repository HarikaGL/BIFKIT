function lam = bkx_lamof(sys, l)
%BKX_LAMOF  Parameter value from the continuation coordinate l (exp(l) for a log-scaled parameter, else l times the scale).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if sys.loglam, lam = exp(l); else, lam = l * sys.lscale; end
end
