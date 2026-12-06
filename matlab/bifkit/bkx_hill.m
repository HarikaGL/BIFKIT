function y = bkx_hill(x, k, n)
%BKX_HILL  x^n/(k^n + x^n)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
y = x .^ n ./ (k .^ n + x .^ n);
end
