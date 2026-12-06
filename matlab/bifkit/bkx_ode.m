function [t, Y] = bkx_ode(rhs, tspan, y0, opt, solver)
%BKX_ODE  ode15s used by every integration in bifkit (one place to change the solver). Only when a
%   time limit is set by bkx_deadline (bk_lhs_classify with 'cycle_time', 'short') does an integration
%   stop, with the error 'bifkit:flow', once the limit has passed; the cycle code treats that as a failed
%   step. The limit is checked at every evaluation of the right-hand side, so it also stops an
%   integration that advances in very small steps. Without a limit (the default) the integration is
%   exactly as before.
%   solver (optional): 'ode15s' (default) or 'ode45' (used by bk_limit_cycles, which falls
%   back to ode15s itself when ode45 fails).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 5 || isempty(solver), solver = 'ode15s'; end
if bkx_deadline('active')
    if bkx_deadline('passed'), error('bifkit:flow', 'time limit of the parameter set reached'); end
    f = rhs;
    rhs = @(tt, yy) checked(f, tt, yy);
end
if strcmpi(solver, 'ode45')
    [t, Y] = ode45(rhs, tspan, y0, opt);
else
    [t, Y] = ode15s(rhs, tspan, y0, opt);
end
end

function dy = checked(f, t, y)
if bkx_deadline('passed'), error('bifkit:flow', 'time limit of the parameter set reached'); end
dy = f(t, y);
end
