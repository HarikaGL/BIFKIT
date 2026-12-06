function y = bkx_abs(x)
%BKX_ABS  |x| that keeps the complex-step derivative (sign taken from the real part).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
y = x .* sign(real(x));
end
