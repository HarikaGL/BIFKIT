function [t, Y, cut] = bkx_ode_limited(rhs, tspan, y0, opt, max_evals)
%BKX_ODE_LIMITED  bkx_ode with a limit on the work: at most max_evals evaluations of the right-hand side.
%   [t, Y, cut] = bkx_ode_limited(rhs, tspan, y0, opt, max_evals)
%   When the limit is reached the integration ends at that time (a terminal event), so the part
%   computed so far is returned; cut is then true. An event function already set in opt is kept.
%   The limit counts evaluations, not seconds, so the result does not depend on the machine.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
nev = 0; t_cut = Inf;
ev0 = odeget(opt, 'Events');
    function dy = counted(tt, yy)
        nev = nev + 1;
        if nev > max_evals && isinf(t_cut), t_cut = tt; end
        dy = rhs(tt, yy);
    end
    function [v, term, dirn] = spent(tt, yy)
        if isinf(t_cut), v = 1; else, v = t_cut - tt; end
        term = 1; dirn = 0;
        if ~isempty(ev0)
            [v0, term0, dir0] = ev0(tt, yy);
            v = [v; v0(:)]; term = [term; term0(:)]; dirn = [dirn; dir0(:)];
        end
    end
[t, Y] = bkx_ode(@counted, tspan, y0, odeset(opt, 'Events', @spent));
cut = ~isinf(t_cut);
end
