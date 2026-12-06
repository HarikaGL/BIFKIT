function c = eqclass(ee)
%EQCLASS  Type of a planar equilibrium from its eigenvalues: sF/uF stable/unstable focus,
%   sN/uN stable/unstable node, S saddle.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if any(abs(imag(ee)) > 1e-12)
    if all(real(ee) < 0), c = 'sF'; else, c = 'uF'; end
elseif all(real(ee) < 0), c = 'sN'; elseif all(real(ee) > 0), c = 'uN'; else, c = 'S'; end
end
