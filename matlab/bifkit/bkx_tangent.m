function [t, A] = bkx_tangent(sys, u, tprev)
%BKX_TANGENT  Unit tangent t of the solution curve at u and the Jacobian matrix A = bkx_GJ(sys, u);
%   with tprev the tangent keeps the direction of tprev.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
A = bkx_GJ(sys, u);
nu = numel(u);
if nargin < 3 || isempty(tprev)
    [~, ~, V] = svd(A); t = V(:, end);
else
    e = zeros(nu, 1); e(end) = 1;
    t = [A; tprev(:)'] \ e;
    if ~all(isfinite(t)), [~, ~, V] = svd(A); t = V(:, end); end
end
t = t / norm(t);
if nargin >= 3 && ~isempty(tprev) && t' * tprev(:) < 0, t = -t; end
end
