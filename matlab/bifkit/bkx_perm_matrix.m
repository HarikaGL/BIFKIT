function S = bkx_perm_matrix(model, swaps)
%BKX_PERM_MATRIX  Permutation matrix of a variable swap given as a struct {'A','App'; ...} or struct.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
n = model.n; S = eye(n);
if isempty(swaps), return; end
if isstruct(swaps)
    f = fieldnames(swaps); c = cell(numel(f), 2);
    for k = 1:numel(f), c(k, :) = {f{k}, swaps.(f{k})}; end
    swaps = c;
end
map = 1:n;
for k = 1:size(swaps, 1)
    a = find(strcmp(model.var_names, bkx_key(model, swaps{k, 1})), 1);
    b = find(strcmp(model.var_names, bkx_key(model, swaps{k, 2})), 1);
    if isempty(a) || isempty(b), error('bifkit:sym', 'symmetry map: %s/%s is not a state variable', swaps{k, 1}, swaps{k, 2}); end
    map(a) = b; map(b) = a;
end
S = zeros(n);
for i = 1:n, S(map(i), i) = 1; end
end
