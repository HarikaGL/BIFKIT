function y = bkx_max(a, b)
%BKX_MAX  Element-wise maximum by real part (complex-step safe).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
t = real(a) >= real(b);
y = a .* t + b .* ~t;
end
