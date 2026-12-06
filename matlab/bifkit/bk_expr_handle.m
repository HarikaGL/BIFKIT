function h = bk_expr_handle(model, expr)
%BK_EXPR_HANDLE  @(x, P) handle of an expression (or the name of a definition) of the model.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
nm = bkx_key(model, expr);
k = find(strcmp(model.def_names, nm), 1);
if ~isempty(k), expr = model.def_exprs{k}; end
[c, ~] = bkx_translate(bkx_key(model, expr), model.ctx);
h = bkx_build_handle(model, ['(', c, ')+0*X(1,:)']);
end
