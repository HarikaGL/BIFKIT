function y = bkx_min(a, b)
%BKX_MIN  Element-wise minimum by real part (complex-step safe).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
t = real(a) <= real(b);
y = a .* t + b .* ~t;
end
