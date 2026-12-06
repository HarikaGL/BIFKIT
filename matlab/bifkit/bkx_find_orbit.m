function [x0, T] = bkx_find_orbit(num, x, lam, rtol, atol, solver, max_evals)
%BKX_FIND_ORBIT  A point on a stable cycle and its period, by simulation from x at parameter lam:
%   the variable with the largest swing is followed, and the period is the mean time between its
%   upward crossings of the mid level (after a transient).
%   solver (optional): 'auto' (default) simulates with the non-stiff ode45 first and repeats
%   the search with ode15s only when ode45 does not finish (a stiff model); 'ode15s' uses ode15s only.
%   max_evals (optional, default 1e6): largest number of right-hand-side evaluations of one search
%   (per solver). The search stops with the error 'bifkit:orbit' when it is reached, so a search can
%   no longer run without end; the number does not depend on the machine.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 6 || isempty(solver), solver = 'auto'; end
if nargin < 7 || isempty(max_evals), max_evals = 1e6; end
P = num.P; if num.jlam, P(num.jlam) = lam; end
nev = 0;
    function dy = f(~, y)
        nev = nev + 1;
        if nev > max_evals, error('bifkit:orbit', 'evaluation limit of the search by simulation reached'); end
        dy = real(num.F(y, P));
    end
opt = odeset('RelTol', rtol, 'AbsTol', atol, 'Jacobian', @(t, y) bk_J(num, y, lam));
xstart = x(:);
if strcmpi(solver, 'auto'), solvers = {'ode45', 'ode15s'}; else, solvers = {'ode15s'}; end
for s = 1:numel(solvers)
    nev = 0; x = xstart; tw = 100; unfinished = false;
    for attempt = 1:8
        try
            [t1, Y] = bkx_ode(@f, [0, tw / 2, tw], x, opt, solvers{s});            % transient
            if abs(t1(end) - tw) > 1e-10 * tw, unfinished = true; break; end
            x = Y(end, :)';
            [t, Y] = bkx_ode(@f, linspace(0, tw, 20000), x, opt, solvers{s});
            if size(Y, 1) ~= 20000, unfinished = true; break; end
        catch err
            if nev > max_evals, unfinished = true; break; end
            rethrow(err);
        end
        [rngv, j] = max(max(Y, [], 1) - min(Y, [], 1));
        mid = 0.5 * (max(Y(:, j)) + min(Y(:, j)));
        up = find(Y(1:end-1, j) < mid & Y(2:end, j) >= mid);
        if numel(up) >= 4 && rngv > 1e-6 * max(1, max(abs(Y(:, j))))
            tc = t(up) + (mid - Y(up, j)) ./ (Y(up+1, j) - Y(up, j)) .* (t(up+1) - t(up));
            T = mean(diff(tc(end-2:end)));
            k = up(end);
            a = (mid - Y(k, j)) / (Y(k+1, j) - Y(k, j));
            x0 = Y(k, :)' + a * (Y(k+1, :)' - Y(k, :)');
            return
        end
        x = Y(end, :)'; tw = tw * 10;
    end
    if ~unfinished, break; end        % the search finished and found no oscillation: no second solver
end
error('bifkit:orbit', 'no sustained oscillation found by simulation at %g', lam);
end
