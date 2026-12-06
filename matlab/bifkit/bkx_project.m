function x = bkx_project(x, C, T, positive, iters)
%BKX_PROJECT  Move x onto {C x = T}: iterative proportional fitting for non-negative laws and
%   positive states (keeps positivity), otherwise the minimum-norm correction.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if isempty(C), return; end
if nargin < 5, iters = 200; end
x = x(:); T = T(:);
if positive && all(C(:) >= 0) && all(T > 0)
    x = max(x, 1e-12 * (max(abs(x)) + 1e-12));
    for it = 1:iters
        for k = 1:size(C, 1)
            sk = C(k, :) * x;
            if sk > 0
                supp = C(k, :) > 0;
                x(supp) = x(supp) * T(k) / sk;
            end
        end
        if max(abs(C * x - T) ./ (abs(T) + 1e-300)) < 1e-12, break; end
    end
    return
end
x = x + C' * ((C * C') \ (T - C * x));
end
