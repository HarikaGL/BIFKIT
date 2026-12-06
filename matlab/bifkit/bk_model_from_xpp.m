function model = bk_model_from_xpp(path, varargin)
%BK_MODEL_FROM_XPP  Model from an XPPAUT .ode file (case-insensitive, like XPP). Supported:
%   x'=, dx/dt=, x(0)=, par/param/p, number, init/i, aux, fixed definitions name=expr,
%   user functions f(x)=..., comments, '@' options (ignored), 'done'.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
[~, nm, ext] = fileparts(path);
o = bkx_opts(struct('name', [nm, ext]), varargin{:});
txt = fileread(path);
lines = regexp(txt, '\r?\n', 'split');
kw = bkx_parse_statements(lines, false, true);
model = bkx_model_from_kw(kw, o.name, false);
end
