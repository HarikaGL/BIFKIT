function cy = bk_limit_cycles(res, hopf, varargin)
%BK_LIMIT_CYCLES  Continue the branch of periodic orbits born at a Hopf point (single shooting:
%   monodromy matrix from the variational equations, phase condition, pseudo-arclength in
%   (y0, T, parameter), restricted to the conservation manifold).
%   cy = bk_limit_cycles(res, start, ...) where start is a Hopf event (res.events(k), kind 'HB'), or a
%   struct('lam', value, 'x', state) near a cycle found by simulation (e.g. res.oscillations(k)): the
%   orbit is then located by simulation and continued in both directions (cycles born at a fold of
%   cycles, at a SNIPER or at a homoclinic orbit, not at a Hopf point).
%   cy = bk_limit_cycles(res, hopf_event, 'max_steps', 400, 'ds', 0.02, 'ds_max', 0.1, 'amp0', 0.01,
%        'lam_range', res.lam_range, 't_max_factor', 50, 'rtol', 1e-8, 'atol', 1e-11, 'verbose', false,
%        'flow_wall', Inf, 'wall', Inf, 'max_evals', 5e5, 'cycle_solver', 'auto', 'ode45_evals', 2e4,
%        'orbit_evals', 1e6, 'message', true)
%   Solver: 'cycle_solver' 'auto' (default) integrates the cycles with the non-stiff ode45 first
%   and switches to ode15s for the rest of the branch when ode45 fails or needs more than 'ode45_evals'
%   right-hand-side evaluations (a stiff model); the same idea as LSODA in Python. 'ode15s' uses the
%   stiff solver for every integration. 'orbit_evals' bounds the search for a cycle by simulation
%   (bkx_find_orbit) when the start is not a Hopf point.
%   Limits: max_steps (continuation steps) and max_evals (right-hand-side evaluations of one
%   integration) do not depend on the machine; wall and flow_wall (seconds) do. wall and
%   flow_wall are Inf by default, so results are the same on every machine; set them only to cap the time.
%   An integration that reaches max_evals (default 500000) is stopped and the continuation tries a
%   smaller step; a note is then printed ('message', false: no note) and the number of such
%   integrations is returned as limit_hits, with the parameter value of the first as limit_lam.
%   Returns a struct: lam, period, xmin, xmax (m x n), stable, multipliers (cell), events (LPC fold of
%   cycles, PD period doubling, NS torus), orbits ({lam, t, X} every 5th orbit), end (reason),
%   end_type ('' | 'SNIPER' | 'homoclinic (saddle-loop, SLC)' | 'Hopf-Hopf connection' | 'Hopf point' |
%   'isola'), end_info, physical (true where every state of the orbit satisfies the constraints of
%   the model) and, for a start from a simulation, end2 / end_type2 / end_info2 for the backward end. A branch started from a simulated cycle that returns to its starting orbit after two
%   folds of cycles is an isola of limit cycles: it is traced once, end = 'closed isola of cycles ...'.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('max_steps', 400, 'ds', 0.02, 'ds_max', 0.1, 'amp0', 1e-2, 'lam_range', [], ...
    't_max_factor', 50, 'rtol', 1e-8, 'atol', 1e-11, 'verbose', false, 'flow_wall', Inf, 'wall', Inf, 'max_evals', 5e5, ...
    'cycle_solver', 'auto', 'ode45_evals', 2e4, 'orbit_evals', 1e6, 'message', true), varargin{:});
if ~any(strcmpi(o.cycle_solver, {'auto', 'ode15s'})), error('bifkit:cycles', 'cycle_solver must be ''auto'' or ''ode15s'''); end
use45 = strcmpi(o.cycle_solver, 'auto');        % ode45 first; set to false once ode45 fails (stiff)
wst = warning('off', 'all'); cleanup = onCleanup(@() warning(wst));
t_all = tic;                                   % 'wall' bounds the WHOLE call (all steps, retries, both directions)
sys = res.sys; num = res.num; n = sys.n; N = sys.N; nr = size(N, 2);
lr = o.lam_range; if isempty(lr), lr = res.lam_range; end
lo = lr(1); hi = lr(2); lam_scale = max(abs(hi - lo), 1e-12);
from_hopf = isfield(hopf, 'kind') && strcmp(hopf.kind, 'HB');
xH = hopf.x(:); lamH = hopf.lam;
if from_hopf
    [~, w, q] = bk_lyapunov_coefficient(sys, xH, lamH);
    T0 = 2 * pi / w;
else
    [xH, T0] = bkx_find_orbit(num, xH, lamH, o.rtol, o.atol, o.cycle_solver, o.orbit_evals);   % a point on a simulated cycle, period
end
xpH = bkx_xpart(sys, lamH); yH = N' * (xH - xpH);
yscale = max(max(abs(xH), sys.typ));
res_tol = max(1e-9, 30 * o.rtol);
W = [ones(nr, 1) / yscale; 1 / T0; 1 / lam_scale];
rec_open = false;                           % set by record when the orbit of a step does not close (shared with run_dir)
    function limit_note()
        % note when integrations were stopped at the limit max_evals
        if cy.limit_hits && o.message
            fprintf(['bk_limit_cycles: %d integration(s) stopped at the limit of max_evals = %g evaluations of the ' ...
                     'right-hand side (first at %s = %.6g). The continuation went on with smaller steps where it ' ...
                     'could. If the branch ends too early, raise the option ''max_evals''.\n'], ...
                    cy.limit_hits, o.max_evals, res.lam_name, cy.limit_lam);
        end
    end
    function d = dxp(lam)
        hh = 1e-6 * max(abs(lam), 1e-3);
        d = (bkx_xpart(sys, lam + hh) - bkx_xpart(sys, lam - hh)) / (2 * hh);
    end
    function [x0, xT, Phi, S, ok] = flow(y0, T, lam)
        x0 = bkx_xpart(sys, lam) + N * y0;
        P = num.P; if num.jlam, P(num.jlam) = lam; end
        t_start = tic; bound = 1e3 * (max(abs(x0)) + yscale); nev = 0;
        timed = isfinite(o.flow_wall) || isfinite(o.wall);   % time limits in use (not by default)
        dl = bkx_deadline('active');                          % time limit of a parameter set in use (bk_lhs_classify, 'cycle_time' 'short')
        function dz = rhs(~, z)
            x = z(1:n); nev = nev + 1;
            % stop: evaluation limit, state out of bounds, and (only when such limits are set) the time limits
            if nev > cap || any(~(abs(x) < bound)) || (timed && (toc(t_start) > o.flow_wall || toc(t_all) > o.wall)) || (dl && bkx_deadline('passed')), error('bifkit:flow', 'flow'); end
            J = bk_J(num, x, lam);
            Ph = reshape(z(n+1:n+n*n), n, n);
            dz = [real(num.F(x, P)); reshape(J * Ph, [], 1); J * z(n+n*n+1:end) + bk_fl(num, x, lam)];
        end
        function Jz = jac(~, z)
            J = sparse(bk_J(num, z(1:n), lam));
            Jz = blkdiag(J, kron(speye(n), J), J);
        end
        z0 = [x0; reshape(eye(n), [], 1); zeros(n, 1)];
        opt = odeset('RelTol', o.rtol, 'AbsTol', o.atol, 'Jacobian', @jac);
        ok = true; xT = []; Phi = []; S = []; zT = [];
        if use45                                    % non-stiff solver first
            cap = min(o.max_evals, o.ode45_evals);
            try
                [tz, Z] = bkx_ode(@rhs, [0, T / 2, T], z0, opt, 'ode45');   % three output times: only these are stored
                if abs(tz(end) - T) <= 1e-10 * max(1, abs(T)) && all(isfinite(Z(end, :)))
                    zT = Z(end, :)';
                else
                    use45 = false;                  % stopped before T (tolerances not met): stiff
                end
            catch
                if nev > cap, use45 = false; end    % too many evaluations: stiff; other failures keep ode45
            end
        end
        if isempty(zT)                              % stiff solver ode15s
            cap = o.max_evals; nev = 0; t_start = tic;
            try
                [~, Z] = bkx_ode(@rhs, [0, T], z0, opt);
                zT = Z(end, :)';
            catch
                if nev > cap                        % stopped at the limit max_evals
                    if ~cy.limit_hits, cy.limit_lam = lam; end
                    cy.limit_hits = cy.limit_hits + 1;
                end
                ok = false; return;
            end
        end
        if ~all(isfinite(zT)), ok = false; return; end
        xT = zT(1:n); Phi = reshape(zT(n+1:n+n*n), n, n); S = zT(n+n*n+1:end);
    end
    function [g, Jm, Phi, ok] = residual_jac(U, yref, fref, extra)
        y0 = U(1:nr); T = U(nr+1); lam = U(nr+2);
        [x0, xT, Phi, S, ok] = flow(y0, T, lam);
        g = []; Jm = [];
        if ~ok, return; end
        R = N' * (xT - x0);
        dR_dy = N' * Phi * N - eye(nr);
        dR_dT = N' * bk_f(num, xT, lam);
        dxl = dxp(lam);
        dR_dl = N' * (S + Phi * dxl - dxl);
        [ev, erow] = extra(U);
        g = [R; (y0 - yref)' * fref; ev];
        Jm = [dR_dy, dR_dT, dR_dl; fref', 0, 0; erow];
    end
    function [U, ok, Phi] = newton(U, yref, fref, extra, maxit)
        if nargin < 5, maxit = 15; end
        ok = false; Phi = [];
        for it = 1:maxit
            [g, Jm, Phi, okf] = residual_jac(U, yref, fref, extra);
            if ~okf, return; end
            gs = [g(1:nr) / yscale; g(nr+1:end)];
            if max(abs(gs)) < res_tol && it > 1, ok = true; return; end
            dU = -(Jm \ g);
            if ~all(isfinite(dU)) || max(abs(dU .* W)) > 0.5, return; end
            U = U + dU;
            if max(abs(dU .* W)) < 1e-9
                [~, ~, Phi, ok] = residual_jac(U, yref, fref, extra); return
            end
        end
    end
    function t_ = null_tangent(V, sec)
        y0_ = V(1:nr); lam_ = V(nr+2);
        x0_ = bkx_xpart(sys, lam_) + N * y0_;
        fr = N' * bk_f(num, x0_, lam_); fr = fr / (norm(fr) + 1e-300);
        [~, Jm, ~, okf] = residual_jac(V, y0_, fr, @(V_) deal(0, zeros(1, nr + 2)));
        if ~okf, t_ = sec; return; end
        Jm = Jm(1:end-1, :) ./ W';
        [~, ~, Vs] = svd(Jm); t_ = Vs(:, end);
        if t_' * sec < 0, t_ = -t_; end
    end
    function k = npos_mu(mu_)
        % nontrivial real multipliers greater than 1
        k = sum(abs(imag(mu_)) < 1e-8 & real(mu_) > 1);
    end
    function k = npos(Phi_)
        mu_ = eig(N' * Phi_ * N); [~, kt_] = min(abs(mu_ - 1)); mu_(kt_) = [];
        k = npos_mu(mu_);
    end
    function k = nfold_mu(mu_)
        % real multipliers beyond +1 (trivial multiplier removed), with the tolerance of the stability flag
        k = sum(abs(imag(mu_)) < 1e-8 & real(mu_) > 1 + 1e-6);
    end
    function k = nfold(Phi_)
        mu_ = eig(N' * Phi_ * N); [~, kt_] = min(abs(mu_ - 1)); mu_(kt_) = [];
        k = nfold_mu(mu_);
    end
    function g = genuine(Phi_)
        mu_ = eig(N' * Phi_ * N);
        g = min(abs(mu_ - 1)) < 1e-3;
    end
[~, info0] = bkx_cycle_end([], struct('lam', [], 'end', ''));   % default end_info (all fields present)
cy = struct('lam', [], 'period', [], 'xmin', zeros(0, n), 'xmax', zeros(0, n), 'stable', false(0, 1), ...
            'multipliers', {{}}, 'events', struct('kind', {}, 'lam', {}, 'x', {}), 'orbits', {cell(0, 3)}, ...
            'final_orbit', {cell(1, 3)}, 'end', '', 'hopf', hopf, 'end_type', '', 'end_info', info0, ...
            'end2', '', 'end_type2', '', 'end_info2', info0, 'physical', false(0, 1), 'limit_hits', 0, 'limit_lam', NaN);
eps_ = o.amp0 * yscale;
if from_hopf
    % first orbit: amplitude constraint along Re(q), phase: no component along Im(q)
    qr_ = real(q) / norm(real(q)); qi_ = imag(q) / (norm(imag(q)) + 1e-300);
    % the amplitude of the cycle goes to zero at the Hopf point, so a small enough first orbit
    % exists: when it is not found at the amplitude amp0, a third of it is tried (at most 4 times)
    for attempt = 1:5
        e1 = eps_;
        [U, ok, Phi] = newton([yH + e1 * qr_; T0; lamH], yH, qi_, @(V) deal((V(1:nr) - yH)' * qr_ - e1, [qr_', 0, 0]));
        if ok, break; end
        eps_ = eps_ / 3;
    end
    if ~ok, cy.end = 'could not start from the Hopf point'; limit_note(); return; end
    U1 = U;
    [U2, ok2, Phi2] = newton(U1 + (U1 - [yH; T0; lamH]), yH, qi_, @(V) deal((V(1:nr) - yH)' * qr_ - 2 * eps_, [qr_', 0, 0]));
    used2 = false;
    if ok2 && abs(U2(nr+2) - lamH) > 0, U = U2; Phi = Phi2; used2 = true; end
    if used2, Uprev = U1; else, Uprev = [yH; T0; lamH]; end
    sec = (U - Uprev) .* W; sec = sec / norm(sec);
    tdir = null_tangent(U, sec);
    record(U, Phi);
    cy.end = run_dir(U, tdir, cy.multipliers{end});
else
    % cycle found by simulation: correct it at fixed parameter, then continue both ways
    fr0 = N' * bk_f(num, xH, lamH); fr0 = fr0 / (norm(fr0) + 1e-300);
    U = [yH; T0; lamH];
    [U, ok, Phi] = newton(U, yH, fr0, @(V) deal(V(nr+2) - lamH, [zeros(1, nr), 0, 1]));
    if ~ok, cy.end = 'could not converge on the simulated cycle'; limit_note(); return; end
    t0 = null_tangent(U, [zeros(nr + 1, 1); 1]);
    W0 = W;
    record(U, Phi);
    endb = run_dir(U, -t0, cy.multipliers{end});
    if strncmp(endb, 'closed isola', 12)            % the whole isola in one direction: done
        cy.end = endb; cy.end2 = endb;
        cy.lam = flipud(cy.lam); cy.period = flipud(cy.period); cy.xmin = flipud(cy.xmin); cy.xmax = flipud(cy.xmax);
        cy.stable = flipud(cy.stable); cy.multipliers = fliplr(cy.multipliers); cy.orbits = flipud(cy.orbits);
        cy.physical = flipud(cy.physical);
        for k = 1:numel(cy.events)
            if isempty(cy.events(k).x), cy.events(k).x = 0.5 * (cy.xmin(1, :) + cy.xmax(1, :)); end
        end
        cy.end_type = 'isola'; cy.end_info = info0; cy.end_type2 = 'isola'; cy.end_info2 = info0;
        limit_note();
        return
    end
    back = cy;                                       % the backward half, reversed below
    back.end = endb;                                 % its end is classified with its own reason text
    [cy.end_type2, cy.end_info2] = bkx_cycle_end(res, back);
    cy.end2 = endb;
    W = W0;
    keep = rmfield(cy, {'lam', 'period', 'xmin', 'xmax', 'stable', 'multipliers', 'orbits', 'events'});
    cy = back; cy.end = ''; cy.lam = []; cy.period = []; cy.xmin = zeros(0, n); cy.xmax = zeros(0, n);
    cy.stable = false(0, 1); cy.physical = false(0, 1); cy.multipliers = {}; cy.orbits = cell(0, 3); cy.events = back.events;
    record(U, Phi);
    cy.end = run_dir(U, t0, cy.multipliers{end});
    cy.end_type2 = keep.end_type2; cy.end_info2 = keep.end_info2; cy.end2 = keep.end2;
    % merge: backward part reversed (without its first point, which is the start) + forward part
    cy.lam = [flipud(back.lam(2:end)); cy.lam]; cy.period = [flipud(back.period(2:end)); cy.period];
    cy.xmin = [flipud(back.xmin(2:end, :)); cy.xmin]; cy.xmax = [flipud(back.xmax(2:end, :)); cy.xmax];
    cy.stable = [flipud(back.stable(2:end)); cy.stable];
    cy.physical = [flipud(back.physical(2:end)); cy.physical];
    cy.multipliers = [fliplr(back.multipliers(2:end)), cy.multipliers];
    cy.orbits = [flipud(back.orbits); cy.orbits];
end
for k = 1:numel(cy.events)
    if isempty(cy.events(k).x), cy.events(k).x = 0.5 * (cy.xmin(end, :) + cy.xmax(end, :)); end
end
[cy.end_type, cy.end_info] = bkx_cycle_end(res, cy);
limit_note();

    function mu = record(U_, Phi_, check_)
        y0r = U_(1:nr); Tr = U_(nr+1); lamr = U_(nr+2);
        x0r = bkx_xpart(sys, lamr) + N * y0r;
        Pr = num.P; if num.jlam, Pr(num.jlam) = lamr; end
        tt = linspace(0, Tr, 600);
        ropt = odeset('RelTol', o.rtol, 'AbsTol', o.atol, 'Jacobian', @(t, x) bk_J(num, x, lamr));
        X = []; nrec = 0;
        function dx = frec(~, x)                    % the orbit with ode45: bounded number of evaluations
            nrec = nrec + 1;
            if nrec > o.ode45_evals, error('bifkit:flow', 'flow'); end
            dx = real(num.F(x, Pr));
        end
        if use45                                    % non-stiff solver first, as in flow
            try
                [~, X] = bkx_ode(@frec, tt, x0r, ropt, 'ode45');
                if size(X, 1) ~= numel(tt) || ~all(isfinite(X(:))), X = []; end
            catch
                X = [];
            end
        end
        if isempty(X)
            try
                [~, X] = bkx_ode(@(t, x) real(num.F(x, Pr)), tt, x0r, ropt);
                if size(X, 1) ~= numel(tt), X = [x0r'; x0r']; end
            catch
                X = [x0r'; x0r'];
            end
        end
        mu = eig(N' * Phi_ * N);
        [~, kt] = min(abs(mu - 1)); mu(kt) = [];            % trivial multiplier
        % a step of the continuation (check_ true): the orbit is stored only if the plain integration over
        % one period returns to its start (within a tenth of the size of the orbit). Next to a saddle a
        % cycle is so sensitive that this integration leaves it, and its minimum and maximum would be
        % those of another trajectory; rec_open then tells run_dir to end the branch.
        if nargin >= 3 && check_ && norm(X(end, :) - X(1, :)) > 0.1 * max(norm(max(X, [], 1) - min(X, [], 1)), 1e-300)
            rec_open = true; return
        end
        cy.lam(end+1, 1) = lamr; cy.period(end+1, 1) = Tr;
        cy.xmin(end+1, :) = min(X, [], 1); cy.xmax(end+1, :) = max(X, [], 1);
        cy.stable(end+1, 1) = all(abs(mu) < 1 - 1e-6); cy.multipliers{end+1} = mu;
        % the cycle is physical when every state of the orbit satisfies the constraints of the model
        ph = true;
        for jx = 1:size(X, 1)
            if ~bkx_physical(sys, X(jx, :)', lamr, 1e-6), ph = false; break; end   % 1e-6: tolerance for integrated states
        end
        cy.physical(end+1, 1) = ph;
        if mod(numel(cy.lam), 5) == 1 || numel(cy.lam) <= 1, cy.orbits(end+1, :) = {lamr, tt(:), X}; end
        cy.final_orbit = {lamr, tt(:), X};
    end

    function endr = run_dir(U, tdir, mu)
        ds = o.ds; endr = 'max steps'; rec_open = false;
        prev_mult = []; Uold = [];
        lamS = U(nr+2); TS = U(nr+1); nev0 = numel(cy.events); amp_peak = 0; amp_hist = []; lpc_T = [];   % closure test, Hopf end, retracing
        hb_lams = [];
        for e_ = res.events, if strcmp(e_.kind, 'HB'), hb_lams(end+1) = e_.lam; end, end %#ok<AGROW>
        for step = 1:o.max_steps
            if toc(t_all) > o.wall || bkx_deadline('passed'), endr = 'wall-clock budget reached'; break; end
            % measure period changes relative to the current period (long periods take few steps)
            Wold = W; W(nr+1) = 1 / max(T0, U(nr+1));
            tdir = (tdir ./ Wold) .* W; tdir = tdir / norm(tdir);
            yc = U(1:nr); lamc = U(nr+2);
            xc = bkx_xpart(sys, lamc) + N * yc;
            fref = N' * bk_f(num, xc, lamc); fref = fref / (norm(fref) + 1e-300);
            yref = yc; Ucur = U; accepted = false; npos_cur = npos_mu(mu);
            while ds >= 1e-6 && toc(t_all) <= o.wall && ~bkx_deadline('passed')
                Up = Ucur + ds * tdir ./ W;
                arcl = @(V) deal(((V - Up) .* W)' * tdir, (tdir .* W)');
                [Un, okn, Phin] = newton(Up, yref, fref, arcl);
                if o.verbose == 2, fprintf('   try ds %g %d %g\n', ds, okn, Un(nr+1)); end
                if okn && Un(nr+1) > 0 && norm((Un - Up) .* W) < 0.6 * ds && genuine(Phin)
                    % guard against jumping to a nearby branch: a real multiplier may cross +1 only at
                    % a fold of cycles (dlam/ds changes sign) - otherwise retry with a smaller step
                    if npos(Phin) ~= npos_cur && ds > 1e-4
                        tt_ = null_tangent(Un, ((Un - Ucur) .* W) / norm((Un - Ucur) .* W));
                        if tt_' * tdir < 0, tt_ = -tt_; end
                        if sign(tt_(end)) == sign(tdir(end)), ds = ds * 0.5; continue; end
                    end
                    accepted = true; break
                end
                ds = ds * 0.5;
            end
            if ~accepted
                if toc(t_all) > o.wall || bkx_deadline('passed'), endr = 'wall-clock budget reached'; else, endr = 'continuation stalled'; end
                break
            end
            sec = (Un - Ucur) .* W; sec = sec / norm(sec);
            tnew = null_tangent(Un, sec);
            if tnew' * tdir < 0, tnew = -tnew; end
            % examined from the first step on: a fold of cycles can lie directly after the Hopf point
            if sign(tnew(end)) ~= sign(tdir(end))
                % refine: dlam/ds changes sign between Ucur and Un; parabola with that slope change
                S = norm((Un - Ucur) .* W); t0_ = tdir(end); t1_ = tnew(end);
                sstar = S * t0_ / (t0_ - t1_);
                lamF = Ucur(nr+2) + (t0_ * sstar / 2) / W(end);
                % a fold of cycles is a point where a real multiplier passes through +1: a turn of the
                % parameter without it is no fold - the branch has passed through a Hopf point or has
                % turned round, and would only retrace itself
                if nfold(Phin) == nfold_mu(mu)
                    if ~isempty(cy.lam) && max(cy.xmax(end, :) - cy.xmin(end, :)) < 0.5 * amp_peak && ~isempty(hb_lams) ...
                            && min(abs(hb_lams - lamF)) < 0.02 * lam_scale
                        endr = 'amplitude returned to zero (another Hopf point)';
                    else
                        endr = 'continuation stalled (the parameter turned back without a fold of cycles)';
                    end
                    break
                end
                cy.events(end+1) = struct('kind', 'LPC', 'lam', lamF, 'x', []);
            end
            mu_new = record(Un, Phin, true);
            if rec_open
                % the orbit of this step cannot be integrated reliably: the branch ends at the last good cycle
                if ~isempty(cy.events) && strcmp(cy.events(end).kind, 'LPC') && isempty(cy.events(end).x), cy.events(end) = []; end
                endr = 'continuation stalled (the cycle is too sensitive to integrate: one period does not return to its start)';
                break
            end
            tdir = tnew; U = Un;
            if ~isempty(cy.events) && strcmp(cy.events(end).kind, 'LPC') && isempty(cy.events(end).x)
                cy.events(end).x = 0.5 * (cy.xmin(end, :) + cy.xmax(end, :));
                lpc_T(end+1) = U(nr+1); %#ok<AGROW>
                % the same fold of cycles (parameter and period) passed again in this direction: the
                % branch retraces itself; stop instead of going round until the step budget is spent
                ke = find(strcmp({cy.events(nev0+1:end-1).kind}, 'LPC')) + nev0;
                if numel(lpc_T) >= 2 && any(abs([cy.events(ke).lam] - cy.events(end).lam) < 1e-4 * lam_scale ...
                        & abs(lpc_T(1:end-1) - lpc_T(end)) < 1e-2 * lpc_T(end))
                    endr = 'branch retraces itself (fold of cycles passed twice)'; break
                end
            end
            if ~isempty(prev_mult)
                % period doubling (PD) and torus (NS): the number of nontrivial multipliers outside the unit
                % circle changes over the step. The multiplier that crossed is the one just outside the circle
                % on the side with more of them: real and negative (through -1) is a period doubling, a
                % complex pair is a torus; real and positive (through +1) is a fold of cycles, counted at
                % the turn of the parameter above. A planar system has one real nontrivial multiplier, so
                % it has no torus.
                mu_o = mu(:); mu_n = mu_new(:);
                out_old = mu_o(abs(mu_o) > 1 + 1e-6); out_new = mu_n(abs(mu_n) > 1 + 1e-6);
                if numel(out_old) ~= numel(out_new)
                    l0 = Ucur(nr+2); l1_ = U(nr+2);
                    xm = 0.5 * (cy.xmin(end, :) + cy.xmax(end, :));
                    grew = numel(out_new) > numel(out_old);
                    if grew, m_out = out_new; m_in = mu_o; l_in = l0; l_out = l1_;
                    else,    m_out = out_old; m_in = mu_n; l_in = l1_; l_out = l0; end
                    [~, kx] = min(abs(m_out)); m_x = m_out(kx);        % the multiplier just outside the circle
                    if abs(imag(m_x)) > 1e-6
                        % complex pair through the unit circle: torus; value interpolated in |mu|
                        cin = abs(m_in(abs(imag(m_in)) > 1e-6 & abs(m_in) <= 1 + 1e-6));
                        lamE = l1_;
                        if ~isempty(cin) && abs(m_x) ~= max(cin)
                            a_in = max(cin);
                            lamE = l_in + (l_out - l_in) * (1 - a_in) / (abs(m_x) - a_in);
                        end
                        cy.events(end+1) = struct('kind', 'NS', 'lam', lamE, 'x', xm);
                    elseif real(m_x) < 0
                        % real multiplier through -1: period doubling; value interpolated in the multiplier
                        rin = real(m_in(abs(imag(m_in)) < 1e-6 & real(m_in) >= -1 - 1e-6));
                        lamE = l1_;
                        if ~isempty(rin) && real(m_x) ~= min(rin)
                            r_in = min(rin);
                            lamE = l_in + (l_out - l_in) * (-1 - r_in) / (real(m_x) - r_in);
                        end
                        cy.events(end+1) = struct('kind', 'PD', 'lam', lamE, 'x', xm);
                    end
                end
            end
            Uold = Ucur;
            prev_mult = mu_new; mu = mu_new;
            ds = min(o.ds_max, ds * 1.3);
            lamU = U(nr+2); TU = U(nr+1);
            if o.verbose && mod(step, 20) == 0
                fprintf('  cycle step %d: %s = %.6g, T = %.6g, stable = %d\n', step, res.lam_name, lamU, TU, cy.stable(end));
            end
            % closed isola of cycles: back at the starting parameter, on the starting orbit (same period),
            % after passing two folds of cycles in this direction
            nlpc = sum(strcmp({cy.events(nev0+1:end).kind}, 'LPC'));
            if ~from_hopf && nlpc >= 2 && (Ucur(nr+2) - lamS) * (lamU - lamS) <= 0
                Tc = Ucur(nr+1) + (TU - Ucur(nr+1)) * (lamS - Ucur(nr+2)) / (lamU - Ucur(nr+2) + realmin);
                if abs(Tc - TS) < 1e-2 * TS, endr = 'closed isola of cycles (returned to the starting orbit)'; break; end
            end
            if ~(lamU >= lo - 0.05 * lam_scale && lamU <= hi + 0.05 * lam_scale), endr = 'left parameter range'; break; end
            if TU > o.t_max_factor * T0
                endr = sprintf('period > %g x initial period (approaching a homoclinic/heteroclinic orbit)', o.t_max_factor); break
            end
            ampn = max(cy.xmax(end, :) - cy.xmin(end, :)); amp_peak = max(amp_peak, ampn);
            amp_hist(end+1) = ampn; %#ok<AGROW>
            % passed through another Hopf point between steps: the amplitude has a deep local minimum
            % next to a Hopf point of the diagram (the branch would otherwise continue through it and
            % retrace itself)
            if numel(amp_hist) >= 3 && amp_hist(end-1) < amp_hist(end-2) && amp_hist(end-1) < amp_hist(end) ...
                    && amp_hist(end-1) < 0.1 * amp_peak && ~isempty(hb_lams) ...
                    && min(abs(hb_lams - cy.lam(end-1))) < 0.02 * lam_scale && step > 5
                endr = 'amplitude returned to zero (another Hopf point)'; break
            end
            if step > 5 && (ampn < 0.2 * eps_ || (ampn < 0.02 * amp_peak && ampn < 5 * eps_))
                endr = 'amplitude returned to zero (another Hopf point)'; break
            end
        end
    end
end
