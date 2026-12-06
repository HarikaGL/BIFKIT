function [b, events, bps] = bkx_analyse_branch(sys, U, T, closed, ends, src, k)
%BKX_ANALYSE_BRANCH  Stability along a traced curve, events (LP, HB, BP) refined by bisection,
%   event points inserted into the branch, and the data for switching at branch points.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
m = size(U, 1); n = sys.n;
X = zeros(m, n); lam = zeros(m, 1); nun = zeros(m, 1); phys = false(m, 1);
psi = zeros(m, 1);                             % sign of the Hopf test function at every point
for i = 1:m
    X(i, :) = bkx_xof(sys, U(i, 1:end-1)')';
    lam(i) = bkx_lamof(sys, U(i, end));
    ev = bkx_stability(sys, X(i, :)', lam(i));
    nun(i) = bkx_nunstable(ev);
    psi(i) = bkx_hopf_test_sign(ev);
    phys(i) = bkx_physical(sys, X(i, :)', lam(i));
end
events = struct('kind', {}, 'lam', {}, 'x', {}, 'branch', {}, 'info', {});
bps = {};
detsgn = zeros(m, 1);
for i = 1:m
    detsgn(i) = sign(det([bkx_GJ(sys, U(i, :)'); T(i, :)]));
end
for i = 1:m-1
    j = i + 1;
    ua = U(i, :)'; ub = U(j, :)';
    u_fold = [];
    % limit point (fold): the parameter component of the tangent changes sign at a REGULAR point of
    % the curve, where the bordered Jacobian [G_u; t] is not singular (Kuznetsov, 2nd ed., Sect. 10.2.2).
    % Where this determinant changes sign in the same step, the step can hold a fold, a branch point
    % and the tip of the pair of states born at a pitchfork (the curve passes through the branch
    % point with a tangent that has no parameter component: a branch point, not a fold). Such a
    % step is examined in parts (resolve_step).
    turn = T(i, end) * T(j, end) < 0;
    sing = detsgn(i) * detsgn(j) < 0;
    tip = false;
    found = {}; resolved = false;
    if sing, [found, resolved] = resolve_step(sys, ua, ub); end
    if resolved
        for q = 1:size(found, 1)
            ue = found{q, 2}; pos = (ue - ua)' * (ub - ua);
            if strcmp(found{q, 1}, 'TIP')
                tip = true;
                events(end+1) = bkx_event('BP', bkx_lamof(sys, ue(end)), bkx_xof(sys, ue(1:end-1)), k, struct('tip', true, 'seg', i, 'pos', pos)); %#ok<AGROW>
            elseif strcmp(found{q, 1}, 'LP')
                events(end+1) = bkx_event('LP', bkx_lamof(sys, ue(end)), bkx_xof(sys, ue(1:end-1)), k, struct('seg', i, 'pos', pos)); %#ok<AGROW>
                if isempty(u_fold), u_fold = ue; end
            end
        end
    elseif turn
        si = sign(T(i, end));
        ue = bkx_bisect(sys, ua, ub, @(u, t) sign(t(end)) == si);
        if ~isempty(ue)
            events(end+1) = bkx_event('LP', bkx_lamof(sys, ue(end)), bkx_xof(sys, ue(1:end-1)), k, struct('seg', i, 'pos', (ue - ua)' * (ub - ua))); %#ok<AGROW>
            u_fold = ue;
        end
    end
    % Hopf: the test function psi_H changes sign between the two points (Kuznetsov, 2nd ed.,
    % Sect. 10.2.2). It does not depend on the fold test, so a Hopf point is also found when a
    % fold lies between the same two points. (A change of the number of unstable eigenvalues by 2
    % is also examined: psi_H keeps its sign when two such changes fall between the two points.)
    if psi(i) * psi(j) < 0 || abs(nun(i) - nun(j)) == 2
        events = hopf_between(sys, events, k, ua, ub, i, psi(i), psi(j), nun(i), nun(j), ua, ub);
    elseif ~isempty(u_fold)
        % A fold lies between the two points and neither test responds. psi_H can have changed sign
        % twice (a Hopf point, and two real eigenvalues mu and -mu next to the fold), so the test is
        % repeated on the two parts of the step, before and after the fold. psi_H is defined at the
        % fold itself (a fold does not change it).
        pf = bkx_hopf_test_sign(bkx_stability(sys, bkx_xof(sys, u_fold(1:end-1)), bkx_lamof(sys, u_fold(end))));
        if pf ~= 0
            events = hopf_between(sys, events, k, ua, u_fold, i, psi(i), pf, NaN, NaN, ua, ub);
            events = hopf_between(sys, events, k, u_fold, ub, i, pf, psi(j), NaN, NaN, ua, ub);
        end
    end
    % branch point: determinant of the bordered Jacobian changes sign (a step that holds the tip of
    % a pitchfork pair was handled above; a step with a fold and a separate branch point is examined here)
    if sing && ~tip && T(i, end) * T(j, end) ~= 0
        ue = bkx_bisect_bp(sys, ua, ub, T(i, :)', T(j, :)');   % stays on this branch, zero of the determinant interpolated
        if ~isempty(ue)
            A = bkx_GJ(sys, ue);
            [~, ~, V] = svd(A);
            tb = V(:, end-1:end)';
            tcur = T(i, :) / norm(T(i, :));
            v = tb(1, :) - (tb(1, :) * tcur') * tcur;
            if norm(v) < 0.3, v = tb(2, :) - (tb(2, :) * tcur') * tcur; end
            v = v / norm(v);
            events(end+1) = bkx_event('BP', bkx_lamof(sys, ue(end)), bkx_xof(sys, ue(1:end-1)), k); %#ok<AGROW>
            bps{end+1} = {ue, v'}; %#ok<AGROW>
        end
    end
end
% insert LP/HB points and the tip of a pitchfork pair between the two points that bracket them
ins = [];
for e = 1:numel(events)
    if (any(strcmp(events(e).kind, {'LP', 'HB'})) || events(e).info.tip) && ~isnan(events(e).info.seg)
        ins(end+1, :) = [events(e).info.seg, e, events(e).info.pos]; %#ok<AGROW>
    end
end
if ~isempty(ins)
    % from the end of the branch to its start; two events between the same two points in their order on the curve
    [~, ord] = sortrows(ins(:, [1 3]), [-1 -2]);
    for r = ord'
        a = ins(r, 1); e = events(ins(r, 2));
        X = [X(1:a, :); e.x; X(a+1:end, :)];
        lam = [lam(1:a); e.lam; lam(a+1:end)];
        nun = [nun(1:a); min(nun(a), nun(a+1)); nun(a+1:end)];
        phys = [phys(1:a); bkx_physical(sys, e.x', e.lam); phys(a+1:end)];
    end
end
for e = 1:numel(events), events(e).info.seg = NaN; if isfield(events(e).info, 'pos'), events(e).info = rmfield(events(e).info, 'pos'); end, end
b = struct('x', X, 'lam', lam, 'n_unstable', nun, 'physical', phys, 'closed', closed, ...
           'ends', {ends}, 'source', src, 'stable', nun == 0);
end

function [out, resolved] = resolve_step(sys, ua, ub)
% Folds, branch points and tips of pitchfork pairs inside one step in which det [G_u; t] changes sign.
%
% Two test functions are used along the curve between ua and ub (Kuznetsov, 2nd ed., Sect. 10.2.2):
% the parameter component of the tangent, t_lam, and the determinant of the bordered Jacobian,
% det [G_u; t]. With t_lam = det G_u / det [G_u; t]:
%   - fold (LP): t_lam changes sign and det [G_u; t] does not (a regular point of the curve);
%   - branch point crossed by this curve: det [G_u; t] changes sign and t_lam does not;
%   - tip of the pair of states born at a pitchfork: both change sign at the same point. The curve
%     passes through the branch point with a tangent that has no parameter component. This point is
%     a branch point and not a fold.
% One step can hold several of these (a fold next to a branch point; a fold, the tip and the mirror
% fold of a pair that is born backwards). The step is therefore divided into `parts` parts, with
% points corrected onto the curve to round-off, and a part in which both functions change sign is
% divided again, `depth` times. Every sign change is then located by bisection. Sign changes that lie
% closer together than `near` (a fraction of the step) are one point: at a branch point the Jacobian
% is singular, so the zeros of the two functions cannot be located more closely than that. At such
% a point an odd number of sign changes of a function is one change, an even number none.
%
% out: cell array {kind, u} in the order along the curve, kind 'LP', 'TIP' or 'BP'. resolved is false
% when the step cannot be examined (the caller then uses the tests at the two ends of the step only).
parts = 10; depth = 3; near = 1e-2;
out = cell(0, 2); resolved = false;
d = ub - ua; L = norm(d);
if L == 0, return; end
dn = d / L;
pa = step_point(sys, ua, ub, d, dn, 0); pb = step_point(sys, ua, ub, d, dn, 1);
if isempty(pa) || isempty(pb), return; end
raw = walk_step(sys, ua, ub, d, dn, L, 0, pa, 1, pb, 0, parts, depth, zeros(0, 2), {});
resolved = true;
if isempty(raw.s), return; end
[~, ord] = sort(raw.s(:, 1));
S = raw.s(ord, :); Uc = raw.u(ord);
g0 = 1;
for r = 1:size(S, 1)
    last = r == size(S, 1);
    if last || S(r + 1, 1) - S(r, 1) >= near           % end of a group of close sign changes
        idx = g0:r;
        nt = mod(sum(S(idx, 2) == 1), 2); ns = mod(sum(S(idx, 2) == 2), 2);
        i1 = idx(find(S(idx, 2) == 1, 1)); i2 = idx(find(S(idx, 2) == 2, 1));
        if nt && ns
            out(end+1, :) = {'TIP', Uc{i2}}; %#ok<AGROW>   % the zero of the determinant
        elseif nt
            out(end+1, :) = {'LP', Uc{i1}}; %#ok<AGROW>
        elseif ns
            out(end+1, :) = {'BP', Uc{i2}}; %#ok<AGROW>
        end
        g0 = r + 1;
    end
end
end

function raw = walk_step(sys, ua, ub, d, dn, L, s0, p0, s1, p1, level, parts, depth, S, Uc)
% sign changes of t_lam (1) and det [G_u; t] (2) between s0 and s1: raw.s = [position, function], raw.u = points
sp = s0; pp = p0;
for q = 1:parts
    sq = s0 + (s1 - s0) * q / parts;
    if q == parts, pq = p1; else, pq = step_point(sys, ua, ub, d, dn, sq); end
    if isempty(pq), continue; end
    turn = pp.st * pq.st < 0; sing = pp.sd * pq.sd < 0;
    if turn && sing && level < depth
        r2 = walk_step(sys, ua, ub, d, dn, L, sp, pp, sq, pq, level + 1, parts, depth, S, Uc);
        S = r2.s; Uc = r2.u;
    else
        if turn
            u = locate_change(sys, ua, ub, d, dn, L, sp, pp, sq, pq, 1);
            S(end+1, :) = [(u - ua)' * d / (L * L), 1]; Uc{end+1} = u; %#ok<AGROW>
        end
        if sing
            u = locate_change(sys, ua, ub, d, dn, L, sp, pp, sq, pq, 2);
            S(end+1, :) = [(u - ua)' * d / (L * L), 2]; Uc{end+1} = u; %#ok<AGROW>
        end
    end
    sp = sq; pp = pq;
end
raw = struct('s', S, 'u', {Uc});
end

function p = step_point(sys, ua, ub, d, dn, sv)
% point of the curve at the fraction sv of the step, with the signs of the two test functions
p = [];
if sv <= 0
    u = ua;
elseif sv >= 1
    u = ub;
else
    [u, ok] = corrector_exact(sys, ua + sv * d, dn);
    if ~ok, return; end
end
[t, A] = bkx_tangent(sys, u, dn);
if ~all(isfinite(t)) || abs(t(:)' * dn) < 0.7, return; end      % the corrector reached the crossing branch
p = struct('u', u, 'st', sign(t(end)), 'sd', sign(det([A; t(:)'])));
end

function u = locate_change(sys, ua, ub, d, dn, L, s0, p0, s1, p1, which)
% bisection on the sign of test function `which` (1: t_lam, 2: det [G_u; t])
lo = s0; hi = s1; u = [];
if which == 1, v0 = p0.st; else, v0 = p0.sd; end
for it = 1:60 %#ok<NASGU>
    sm = 0.5 * (lo + hi);
    pm = step_point(sys, ua, ub, d, dn, sm);
    if isempty(pm), break; end
    u = pm.u;
    if which == 1, vm = pm.st; else, vm = pm.sd; end
    if vm == v0, lo = sm; else, hi = sm; end
    if (hi - lo) * L < 1e-11, break; end
end
if isempty(u), u = 0.5 * (p0.u + p1.u); end
end

function [u, ok] = corrector_exact(sys, up, t)
% Newton on [G(u); t.(u - up)] = 0, continued until the correction reaches round-off. Next to a
% branch point the matrix of this system is nearly singular, and a point accepted at the usual
% tolerance of the corrector can lie off the curve by much more than that tolerance. The tests that
% separate a fold from the tip of a pitchfork pair need points on the curve.
u = up(:); t = t(:)'; ok = false;
for it = 1:60 %#ok<NASGU>
    g = bkx_G(sys, u); A = bkx_GJ(sys, u);
    if ~all(isfinite(g)) || ~all(isfinite(A(:))), return; end
    du = -([A; t] \ [g; t * (u - up)]);
    if ~all(isfinite(du)), return; end
    u = u + du;
    if norm(du) <= 1e-13 * (1 + norm(u))
        ok = bkx_converged(sys, u, [], 1e-9); return
    end
end
end

function events = hopf_between(sys, events, k, ua, ub, i, pa, pb, na, nb, wa, wb)
% Hopf point on the curve between ua and ub (pa, pb: sign of psi_H there; na, nb: number of
% unstable eigenvalues there, NaN when not used); wa, wb are the two points of the step, which
% give the place of the event on the branch.
by_count = ~isnan(na) && ~isnan(nb) && abs(na - nb) == 2;
if ~(pa * pb < 0 || by_count)
    return
end
if by_count                                % the pair is bracketed by the count of unstable eigenvalues
    cnt = @(u, t) bkx_nunstable(bkx_stability(sys, bkx_xof(sys, u(1:end-1)), bkx_lamof(sys, u(end)))) == na;
else                                       % the same test as at the two points
    cnt = @(u, t) bkx_hopf_test_sign(bkx_stability(sys, bkx_xof(sys, u(1:end-1)), bkx_lamof(sys, u(end)))) == pa;
end
ue = bkx_bisect(sys, ua, ub, cnt);
if isempty(ue)
    return
end
ue = bkx_hopf_refine(sys, ua, ub, ue);     % Re of the pair = 0, not = the count threshold
x = bkx_xof(sys, ue(1:end-1)); l = bkx_lamof(sys, ue(end));
ev = bkx_stability(sys, x, l);
% the critical eigenvalue is chosen among the complex ones only, so that a real
% eigenvalue near 0 is not taken for the Hopf pair
tolc = 1e-10 * max(1, max(abs(ev)));
cplx = find(abs(imag(ev)) > tolc);
if isempty(cplx)
    w = 0; on_axis = false;
else
    [~, kk] = min(abs(real(ev(cplx))));
    w = abs(imag(ev(cplx(kk))));
    % a Hopf point needs the complex pair itself on the imaginary axis
    % (Kuznetsov, 2nd ed., Sect. 5.4); two real eigenvalues crossing in one step are not a Hopf point
    on_axis = abs(real(ev(cplx(kk)))) <= 1e-6 * max(1, max(abs(ev)));
end
if w > 1e-10 && on_axis
    try
        l1 = bk_lyapunov_coefficient(sys, x, l);
    catch
        l1 = NaN;
    end
    if l1 < 0, crit = 'supercritical'; elseif l1 > 0, crit = 'subcritical'; else, crit = 'degenerate/unknown'; end
    events(end+1) = bkx_event('HB', l, x, k, struct('omega', w, 'period', 2*pi/w, 'l1', l1, ...
                              'criticality', crit, 'seg', i, 'pos', (ue - wa)' * (wb - wa)));
end
end
