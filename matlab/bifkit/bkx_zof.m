function z = bkx_zof(sys, x)
%BKX_ZOF  Scaled coordinate z of a state x: z = asinh(x ./ s).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
z = asinh(x(:) ./ sys.s);
end
