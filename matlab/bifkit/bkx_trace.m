function [U, T, closed, ends] = bkx_trace(sys, u0, opts, t0)
%BKX_TRACE  Pseudo-arclength continuation from u0 in both directions (one if t0 is given).
%   U, T: points and unit tangents as rows. Detects closed loops (isolas) and retracing.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
u0 = u0(:);
if nargin < 4 || isempty(t0)
    tinit = bkx_tangent(sys, u0); dirs = [1, -1];
else
    tinit = t0(:) / norm(t0); dirs = 1;
end
runsU = {}; runsT = {}; ends = {}; closed = false;
for sgn = dirs
    u = u0; t = sgn * tinit; ds = opts.ds;
    pts = u0'; tans = t'; endr = 'max steps'; maxd = 0;
    for step = 1:opts.max_steps
        up = u + ds * t;
        [un, ok, it] = bkx_corrector(sys, up, t);
        if ok
            if (un - u)' * t <= 0 || norm(un - up) > 0.5 * ds + 1e-12, ok = false; end
        end
        if ok
            tn = bkx_tangent(sys, un, t);
            if ~all(isfinite(tn)), ok = false; end
        end
        if ok && tn' * t < 0.95 && ds > opts.ds_min * 10, ok = false; end
        if ~ok
            ds = ds * 0.5;
            if ds < opts.ds_min, endr = 'stalled'; break; end
            continue
        end
        u = un; t = tn;
        pts(end+1, :) = u'; tans(end+1, :) = t'; %#ok<AGROW>
        if it <= 3, f = 1.5; elseif it <= 6, f = 1.0; else, f = 0.6; end
        ds = min(opts.ds_max, ds * f);
        maxd = max(maxd, norm(u - u0));
        if u(end) < opts.lmin, endr = 'parameter min'; break; end
        if u(end) > opts.lmax, endr = 'parameter max'; break; end
        if max(abs(sys.s .* sinh(u(1:end-1)))) > sinh(opts.zmax) * max(sys.s), endr = 'unbounded'; break; end   % stop on the size of x, not of z
        nstep = size(pts, 1);
        if sgn == 1 && nstep > 10 && maxd > 4 * ds && norm(u - u0) < 1.5 * ds && t' * tinit > 0
            closed = true; endr = 'closed loop'; break
        end
        if nstep > 40 && mod(nstep, 10) == 0
            Pp = pts(1:end-25, :);
            dd = sqrt(sum((Pp - repmat(u', size(Pp, 1), 1)).^2, 2));
            [dmin, j] = min(dd);
            if dmin < 0.5 * ds
                if sgn == 1 && tans(j, :) * t > 0 && j < 4
                    closed = true; endr = 'closed loop';
                else
                    endr = 'retraced';
                end
                pts = pts(1:end-1, :); tans = tans(1:end-1, :);
                break
            end
        end
    end
    runsU{end+1} = pts; runsT{end+1} = tans; ends{end+1} = endr; %#ok<AGROW>
    if closed, break; end
end
if closed
    U = [runsU{1}; runsU{1}(1, :)]; T = [runsT{1}; runsT{1}(1, :)];
elseif numel(runsU) == 1
    U = runsU{1}; T = runsT{1};
else
    U2 = flipud(runsU{2}); T2 = -flipud(runsT{2});
    U = [U2(1:end-1, :); runsU{1}]; T = [T2(1:end-1, :); runsT{1}];
end
end
