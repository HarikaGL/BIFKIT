function events = bkx_merge_branch_points(events, span, xscale)
%BKX_MERGE_BRANCH_POINTS  One event for one branch point (as _merge_branch_points in bifkit.py).
%   A branch point is met on every branch that passes through it: as a sign change of det [G_u; t]
%   on a branch that crosses it, and as the turn of the parameter on the pair of states born at a
%   pitchfork (the tip of the pair). The first crossing event is kept; it is marked as a pitchfork
%   when a tip lies on it (the bifurcating branch has no parameter component in its tangent there)
%   and as a crossing of two branches when a second branch crosses it (transcritical). A tip with no
%   crossing event at the same point is kept as the branch point.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 3, xscale = 0; end
ne = numel(events);
keep = true(1, ne);
kept = [];                                     % indices of the crossing events that are kept
for e = 1:ne
    if ~strcmp(events(e).kind, 'BP') || events(e).info.tip, continue; end
    twin = 0;
    for f = kept
        if abs(events(f).lam - events(e).lam) < 1e-4 * span && bkx_same_state(events(f).x, events(e).x), twin = f; break; end
    end
    if twin == 0
        kept(end+1) = e; %#ok<AGROW>
    else
        events(twin).info.crossing = true; keep(e) = false;
    end
end
tips = [];
for e = 1:ne
    if ~strcmp(events(e).kind, 'BP') || ~events(e).info.tip, continue; end
    % the tip is located less sharply than a crossing (the curve is singular there): parameter within
    % 1e-4 of the range and state within 1 % (of the state, or of the typical size of the states when
    % the state itself is near zero)
    twin = 0;
    for f = [kept, tips]
        if abs(events(f).lam - events(e).lam) < 1e-4 * span && ...
                norm(events(f).x - events(e).x) <= 1e-2 * max([norm(events(f).x), xscale, realmin])
            twin = f; break
        end
    end
    if twin == 0
        tips(end+1) = e; twin = e; %#ok<AGROW>
    else
        keep(e) = false;
    end
    events(twin).info.pitchfork = true;
    events(twin).info.tips(end+1) = events(e).branch;      % the branches that turn round at this point
end
events = events(keep);
end
