function k = bkx_nunstable(ev)
%BKX_NUNSTABLE  Number of eigenvalues with Re mu > 1e-10 * max(1, max |mu|): the one "unstable" test
%   used everywhere in bifkit (steady states, Hopf bisection, classification).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if isempty(ev), k = 0; return; end
k = sum(real(ev) > 1e-10 * max(1, max(abs(ev))));
end
