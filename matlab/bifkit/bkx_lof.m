function l = bkx_lof(sys, lam)
%BKX_LOF  Continuation coordinate l of a parameter value (log for a log-scaled parameter, else the value divided by the scale).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if sys.loglam, l = log(lam); else, l = lam / sys.lscale; end
end
