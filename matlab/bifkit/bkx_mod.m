function y = bkx_mod(a, b)
%BKX_MOD  mod(a, b) for a model equation, written as a - b*floor(a/b) (the result has the sign of b).
%   The step part is taken from the real parts, so that the complex-step derivative is kept.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
y = a - b .* floor(real(a) ./ real(b));
end
