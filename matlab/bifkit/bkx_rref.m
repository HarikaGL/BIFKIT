function A = bkx_rref(A, tol)
%BKX_RREF  Reduced row echelon form of A with partial pivoting; entries below tol (default 1e-9) count as zero.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, tol = 1e-9; end
[rows, cols] = size(A);
r = 1;
for c = 1:cols
    if r > rows, break; end
    [~, p] = max(abs(A(r:end, c))); p = p + r - 1;
    if abs(A(p, c)) < tol, continue; end
    A([r p], :) = A([p r], :);
    A(r, :) = A(r, :) / A(r, c);
    for i = 1:rows
        if i ~= r, A(i, :) = A(i, :) - A(i, c) * A(r, :); end
    end
    r = r + 1;
end
A(abs(A) < tol) = 0;
A = A(1:r-1, :);
end
