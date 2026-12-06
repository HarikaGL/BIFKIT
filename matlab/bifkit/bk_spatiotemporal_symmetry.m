function [shift, err] = bk_spatiotemporal_symmetry(model, swaps, t, X)
%BK_SPATIOTEMPORAL_SYMMETRY  Time shift (fraction of the period) minimising |S x(t) - x(t+tau)| for
%   an orbit sampled over one period (last sample = first). 0: pointwise symmetric orbit;
%   1/2: x(t + T/2) = S x(t) (symmetry-breaking Hopf).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
S = bkx_perm_matrix(model, swaps);
Y = X * S';
m = numel(t) - 1; Xc = X(1:m, :); Yc = Y(1:m, :);
errs = zeros(m, 1);
for k = 0:m-1
    errs(k+1) = norm(Yc - circshift(Xc, -k, 1), 'fro') / norm(Xc, 'fro');
end
[err, k] = min(errs); shift = (k - 1) / m;
end
