function [x, osc, amp] = bkx_settle(num, x0, lam, t_max, t0, max_evals, wall)
%BKX_SETTLE  Integrate in chunks of growing length until nearly steady. Returns the final state,
%   or [] on blow-up, failure or exhausted budget. Stops early (returning the state) when the
%   residual no longer decreases, e.g. on an oscillation (then osc = true). amp: the largest
%   peak-to-peak range of a variable over the last 30% of the final chunk, relative to the size of
%   that variable (its mean absolute value, but not less than 1e-6 of the largest variable, so that
%   a variable close to zero does not inflate it). amp is large on a limit cycle and small on a
%   slowly damped focus. Tolerances and stopping rule are the same as in _settle of bifkit.py.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4 || isempty(t_max), t_max = 1e7; end
if nargin < 5 || isempty(t0), t0 = 10; end
if nargin < 6 || isempty(max_evals), max_evals = 60000; end
if nargin < 7 || isempty(wall), wall = Inf; end   % no time limit by default (max_evals only), same result on every machine
osc = false; amp = 0;
x = x0(:);
F = num.F; P = num.P; if num.jlam, P(num.jlam) = lam; end
tstart = tic; cnt = 0;
    function dx = rhs(~, y)
        cnt = cnt + 1;
        if cnt > max_evals || (mod(cnt, 200) == 0 && toc(tstart) > wall)
            error('bifkit:budget', 'budget');
        end
        dx = real(F(y, P));
    end
jac = @(t, y) bk_J(num, y, lam);
T = t0; total = 0; hist = [];
while total < t_max
    ax = abs(x);
    opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-12 + 1e-8 * max(ax, 1e-6 * max(ax)), 'Jacobian', jac);
    try
        w = warning('off', 'all');
        [~, Y] = bkx_ode(@rhs, [0, T], x, opt);
        warning(w);
    catch
        warning(w); x = []; return
    end
    xn = Y(end, :)';
    if ~all(isfinite(xn)), x = []; return; end
    x = xn; total = total + T;
    if max(abs(x)) > 1e12, x = []; return; end
    fx = bk_f(num, x, lam);
    scale = abs(x) + 1e-6 * max(abs(x)) + 1e-300;
    res = max(abs(fx) ./ scale);
    if res * T < 1e-3, return; end
    hist(end+1) = res; %#ok<AGROW>
    % the residual no longer decreases (after two or after three chunks): stop here
    if (numel(hist) >= 3 && hist(end) > 0.3 * hist(end-1)) || (numel(hist) == 2 && hist(2) > 0.5 * hist(1))
        osc = res * T > 1;
        tail = Y(max(1, floor(0.7 * size(Y, 1))):end, :);
        sz = mean(abs(tail), 1);
        amp = max((max(tail, [], 1) - min(tail, [], 1)) ./ (sz + 1e-6 * max(sz) + 1e-300));
        return
    end
    T = T * 10;
end
end
