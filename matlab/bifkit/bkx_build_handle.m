function h = bkx_build_handle(model, code)
%BKX_BUILD_HANDLE  @(X,P) handle for translated code; user functions are created first in this
%   workspace so the handle captures them (works with parfor: handles carry their workspace).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
for k = 1:numel(model.fun_names)
    a = strjoin(cellfun(@(s) ['a_', s], model.fun_args{k}, 'UniformOutput', false), ',');
    eval(sprintf('uf_%s = @(%s,P) %s;', model.fun_names{k}, a, model.fun_code{k}));
end
h = eval(['@(X,P) ', code]);
end
