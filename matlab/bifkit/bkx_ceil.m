function y = bkx_ceil(x)
%BKX_CEIL  ceil(x) for a model equation: taken from the real part, so that the complex-step
%   derivative is 0 (the derivative of a step function away from its jumps).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
y = ceil(real(x));
end
