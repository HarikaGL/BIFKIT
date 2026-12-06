function y = bkx_heav(x)
%BKX_HEAV  Heaviside step (1/2 at 0), real part only.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
y = double(real(x) > 0) + 0.5 * double(real(x) == 0);
end
