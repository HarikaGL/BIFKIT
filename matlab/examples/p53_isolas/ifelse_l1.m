function v = ifelse_l1(e)
%IFELSE_L1  First Lyapunov coefficient of a Hopf event (NaN for other events).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
v = NaN; if isstruct(e.info) && isfield(e.info, 'l1'), v = e.info.l1; end
end
