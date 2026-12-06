function y = bk_output(num, name, X, lam)
%BK_OUTPUT  Values of a variable, definition, aux output or the parameter itself at states
%   X (m x n, one state per row) and parameter values lam (m x 1 or scalar).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
model = num.model;
name = bkx_key(model, name);
m = size(X, 1);
lam = lam(:); if numel(lam) == 1, lam = repmat(lam, m, 1); end
iv = find(strcmp(model.var_names, name), 1);
if ~isempty(iv), y = X(:, iv); return; end
if strcmp(name, num.lam_name), y = lam; return; end
io = find(strcmp(model.out_names, name), 1);
if isempty(io), error('bifkit:output', '''%s'' is not a variable, definition or aux output', name); end
y = zeros(m, 1);
P = num.P;
for i = 1:m
    if num.jlam, P(num.jlam) = lam(i); end
    o = real(num.O(X(i, :)', P));
    y(i) = o(io);
end
end
