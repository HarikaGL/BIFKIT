function out = bk_orbit_diagram(model, parameter, values, var, varargin)
%BK_ORBIT_DIAGRAM  Min/max of var on the attractor reached by simulation, sweeping the parameter
%   (and back). Rows of out: [value, min, max, direction (1 forward, 2 backward)].
%   out = bk_orbit_diagram(model, parameter, values, var, 'parameters', struct(), 'x0', [], ...
%             't_transient', [], 't_record', [], 'both_directions', true, 'max_evals', 1e6)
%   max_evals: limit of the work of one simulation, the largest number of evaluations of the
%   right-hand side (does not depend on the machine). A simulation that reaches it ends there and
%   a note is printed; raise max_evals, or give t_transient and t_record, when that happens.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('parameters', struct(), 'x0', [], 't_transient', [], 't_record', [], 'both_directions', true, 'max_evals', 1e6), varargin{:});
num = bkx_numeric(model, parameter, o.parameters);
x = o.x0; if isempty(x), x = model.initial; end; x = x(:);
seqs = {values(:)'}; if o.both_directions, seqs{2} = fliplr(values(:)'); end
out = zeros(0, 4); n_cut = 0; first_cut = NaN;
for dirn = 1:numel(seqs)
    for lam = seqs{dirn}
        ev = eig(bk_J(num, x, lam)); re = abs(real(ev)); re = re(re > 1e-12);
        if isempty(re), slow = 1; else, slow = max(min(re), 1e-8); end
        tt = o.t_transient; if isempty(tt), tt = min(50 / slow, 1e7); end
        tr = o.t_record; if isempty(tr), tr = min(20 / slow, 1e6); end
        P = num.P; P(num.jlam) = lam;
        f = @(t, y) real(num.F(y, P)); opt = odeset('RelTol', 1e-8, 'AbsTol', 1e-12, 'Jacobian', @(t, y) bk_J(num, y, lam));
        [~, Y1, c1] = bkx_ode_limited(f, [0 tt], x, opt, o.max_evals); x = Y1(end, :)';
        [~, Y2, c2] = bkx_ode_limited(f, linspace(0, tr, 4000), x, opt, o.max_evals);
        if c1 || c2, n_cut = n_cut + 1; if isnan(first_cut), first_cut = lam; end, end
        y = bk_output(num, var, Y2, lam);
        out(end+1, :) = [lam, min(y), max(y), dirn]; %#ok<AGROW>
        x = Y2(end, :)';
    end
end
if n_cut
    fprintf(['bk_orbit_diagram: at %d parameter value(s) (first at %s = %.6g) a simulation stopped at the limit of ' ...
             'max_evals = %g evaluations of the right-hand side, so the minimum and maximum there come from a ' ...
             'shorter simulation. Raise the option ''max_evals'', or give ''t_transient'' and ''t_record''.\n'], ...
            n_cut, char(parameter), first_cut, o.max_evals);
end
end
