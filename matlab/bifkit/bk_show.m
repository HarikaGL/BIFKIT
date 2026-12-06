function eqs = bk_show(model)
%BK_SHOW  Print the equations of a model after substitution of the definitions.
%   bk_show(model) prints one line "dx/dt = ..." for every variable. Every name of a definition
%   is replaced by its expression in brackets (definitions may use each other).
%   eqs = bk_show(model) returns the lines as a cell array and prints nothing.
%   The same job as Model.show in Python; the expressions are printed as written in the model,
%   not rearranged.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
lines = cell(1, model.n);
for i = 1:model.n
    e = model.eq_exprs{i};
    for pass = 1:51
        old = e;
        for k = 1:numel(model.def_names)
            pat = ['(?<![\w.])', regexptranslate('escape', model.def_names{k}), '(?![\w(])'];
            e = regexprep(e, pat, ['(', strrep(strrep(model.def_exprs{k}, '\', '\\'), '$', '\$'), ')']);
        end
        if strcmp(e, old), break; end
        if pass == 51, error('bifkit:show', 'definitions refer to each other in a cycle'); end
    end
    lines{i} = sprintf('d%s/dt = %s', model.var_names{i}, e);
    if nargout == 0, fprintf('%s\n', lines{i}); end
end
if nargout > 0, eqs = lines; end
end
