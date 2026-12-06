function model = bk_model_from_text(text, varargin)
%BK_MODEL_FROM_TEXT  Model from text, one statement per line (same format as bifkit.py):
%     x' = ...   or  dx/dt = ...       ODE
%     name = ...                        definition (intermediate quantity)
%     f(x,k) = ...                      user function
%     aux name = ...                    extra output that can be plotted
%     total T = x + y + ...             conserved total (T can then be the bifurcation parameter)
%     par a=1, b=2                      parameters
%     init x=0.1, y=2                   initial values
%   '#' starts a comment; ^ or ** for powers.
%   model = bk_model_from_text(text, 'name', 'my model', 'case_sensitive', true)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('name', 'model', 'case_sensitive', true), varargin{:});
if iscell(text)
    lines = text;
else
    lines = regexp(text, '\r?\n', 'split');
end
kw = bkx_parse_statements(lines, o.case_sensitive, false);
model = bkx_model_from_kw(kw, o.name, o.case_sensitive);
end
