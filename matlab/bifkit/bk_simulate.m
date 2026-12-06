function [t, X] = bk_simulate(model, varargin)
%BK_SIMULATE  Time course. [t, X] = bk_simulate(model, 'x0', x0, 't_end', 1000,
%   'parameters', struct(...), 'n_points', 2000, 'max_evals', 1e6). X is numel(t) x n.
%   max_evals: limit of the work, the largest number of evaluations of the right-hand side (does not
%   depend on the machine). When it is reached the time course ends there, a note is printed and
%   the part computed so far is returned; raise max_evals to go on.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('x0', [], 't_end', 1000, 'parameters', struct(), 'n_points', 2000, 'max_evals', 1e6), varargin{:});
num = bkx_numeric(model, '', o.parameters);
x0 = o.x0; if isempty(x0), x0 = model.initial; end
if any(~isfinite(x0)), error('bifkit:sim', 'initial state missing; pass x0 or give init values'); end
te = linspace(0, o.t_end, o.n_points);
opt = odeset('RelTol', 1e-8, 'AbsTol', 1e-12, 'Jacobian', @(t, y) bk_J(num, y, []));
[t, X, cut] = bkx_ode_limited(@(t, y) bk_f(num, y, []), te, x0(:), opt, o.max_evals);
if cut
    fprintf(['bk_simulate: stopped at t = %.6g (t_end = %g): the limit of max_evals = %g evaluations of the ' ...
             'right-hand side was reached. The time course up to there is returned; raise the option ' ...
             '''max_evals'' to go on.\n'], t(end), o.t_end, o.max_evals);
end
end
