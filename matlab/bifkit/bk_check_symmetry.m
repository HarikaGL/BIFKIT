function err = bk_check_symmetry(model, swaps, parameters, trials)
%BK_CHECK_SYMMETRY  Relative equivariance error max|S f(x) - f(S x)|/|f(x)| over random positive x
%   (~1e-16: the swap is a symmetry). Declared totals must map onto totals with equal values.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 3, parameters = struct(); end
if nargin < 4, trials = 5; end
num = bkx_numeric(model, '', parameters);
S = bkx_perm_matrix(model, swaps);
err = 0;
for t = 1:trials
    x = 0.1 + 1.9 * rand(model.n, 1);
    fx = bk_f(num, x, []);
    err = max(err, norm(S * fx - bk_f(num, S * x, [])) / (norm(fx) + 1e-300));
end
for k = 1:numel(model.total_names)
    img = model.total_rows(k, :) * S';
    hit = find(all(abs(model.total_rows - img) < 1e-12, 2), 1);
    pk = num.P(strcmp(model.par_names, model.total_names{k}));
    if isempty(hit) || abs(pk - num.P(strcmp(model.par_names, model.total_names{hit}))) > 1e-12 * max(1, abs(pk))
        err = max(err, 1);
    end
end
end
