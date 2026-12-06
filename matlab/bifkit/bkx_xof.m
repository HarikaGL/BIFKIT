function x = bkx_xof(sys, z)
%BKX_XOF  State x from the scaled coordinate z: x = s .* sinh(z).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
x = sys.s .* sinh(z(:));
end
