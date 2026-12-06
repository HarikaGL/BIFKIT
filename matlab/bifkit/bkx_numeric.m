function num = bkx_numeric(model, lam_name, overrides)
%BKX_NUMERIC  Numeric functions of the model with all parameters fixed except lam_name (may be '').
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
P = model.par_values(:);
if nargin < 3 || isempty(overrides), overrides = struct(); end
if iscell(overrides)
    s = struct(); for k = 1:2:numel(overrides), s.(overrides{k}) = overrides{k+1}; end
    overrides = s;
end
f = fieldnames(overrides);
for k = 1:numel(f)
    nm = bkx_key(model, f{k});
    j = find(strcmp(model.par_names, nm), 1);
    if isempty(j), error('bifkit:par', 'unknown parameter ''%s''', f{k}); end
    P(j) = double(overrides.(f{k}));
end
num = struct('model', model, 'F', model.F, 'O', model.O, 'P', P, 'n', model.n, 'jlam', 0, 'lam_name', '');
if nargin >= 2 && ~isempty(lam_name)
    nm = bkx_key(model, lam_name);
    j = find(strcmp(model.par_names, nm), 1);
    if isempty(j)
        error('bifkit:par', 'unknown bifurcation parameter ''%s''; parameters are %s', lam_name, ...
              strjoin(sort(model.par_names), ', '));
    end
    num.jlam = j; num.lam_name = nm;
end
end
