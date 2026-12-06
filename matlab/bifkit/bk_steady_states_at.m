function [X, info] = bk_steady_states_at(res, lam, varargin)
%BK_STEADY_STATES_AT  All isolated steady states at one parameter value of a polynomial (mass-
%   action) or rational (Michaelis-Menten, Hill functions with integer exponents) model, by total-
%   degree homotopy continuation: every complex solution of the steady-state equations (kept rows
%   of f plus the conservation laws) is followed from a start system y_i^d_i = 1 with known roots,
%   so no real positive state is missed (with probability one).
%   [X, info] = bk_steady_states_at(res, lam, 'max_paths', 4096, 'seed', 0)
%   X: k x n physical steady states. info.applies is false (with info.reason) when the model is
%   not polynomial or rational in the states, or the Bezout number exceeds max_paths.
%   Rational model: the equations are replaced by their numerators (bkx_rational_numerators, needs
%   the Symbolic Math Toolbox); every end point is then tested on the original equations. The paths of
%   a rational model are followed with the exact Jacobian of the numerators (as in bifkit.py), after
%   it has been compared with the numerical Jacobian at random points; a polynomial model uses the
%   numerical Jacobian (Cauchy averages, exact for polynomials, no toolbox).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('max_paths', 4096, 'seed', 0), varargin{:});
if isfield(res, 'sys'), sys = res.sys; else, sys = res; end
rstate = rng; rng(o.seed); cleanup = onCleanup(@() rng(rstate)); rs = [];
n = sys.n; num = sys.num;
P = num.P; if num.jlam, P(num.jlam) = lam; end
sc = max(abs(bkx_xpart(sys, lam)), sys.typ);          % n x 1
keep = sys.keep; C = sys.C; T = bkx_Tof(sys, lam);
Fc = @(Xc) num.F(Xc, P);                               % right-hand sides for complex states (n x K)
    function V = E0(Y)                                 % Y: K x n complex -> K x n equations
        Xc = (Y .* sc.').';
        Fv = Fc(Xc);
        V = Fv(keep, :);
        if sys.m, V = [V; C * Xc - T]; end
        V = V.';
    end
    function Jx = DEexact(Yj)                          % Jacobian of E from the derivatives of the numerators, K x n x n
        Xj = (Yj .* sc.').'; Kj = size(Yj, 1);
        Jx = complex(zeros(Kj, n, n));
        for ja = 1:numel(krows)
            cj = Ji{krows(ja)}.cols;
            if isempty(cj), continue; end
            dj = cell(1, numel(cj)); [dj{:}] = Ji{krows(ja)}.fun(Xj, lam);
            for jb = 1:numel(cj)
                Jx(:, ja, cj(jb)) = (dj{jb} + 0 * Xj(1, :)).' * (w(ja) * sc(cj(jb)));
            end
        end
        for jr = 1:sys.m
            Jx(:, numel(krows) + jr, :) = repmat(reshape(full(C(jr, :)) .* sc.' * w(numel(krows) + jr), 1, 1, n), Kj, 1, 1);
        end
    end
Yr = exp(2i * pi * rand(32, n));
Ji = {}; krows = 1:n; krows = krows(keep);              % rows of f that are kept (the others are conservation laws)
w = 1 ./ (median(abs(E0(Yr)), 1) + 1e-300);
E = @(Y) E0(Y) .* w;
info = struct('applies', false, 'degrees', [], 'bezout', NaN, 'finite_solutions', 0, 'reason', '');
deg = bkx_degrees(E, n, rs);
if isempty(deg)
    % not polynomial: a rational model becomes polynomial when every right-hand side is replaced by
    % its numerator (the same step as in bifkit.py)
    [fi, why, Ji] = bkx_rational_numerators(num);
    if ~isempty(fi)
        Fc = @(Xc) numer_values(fi, Xc, lam);
        w = 1 ./ (median(abs(E0(Yr)), 1) + 1e-300);
        E = @(Y) E0(Y) .* w;
        deg = bkx_degrees(E, n, rs);
        if isempty(deg), why = 'not a polynomial or rational system in the state variables'; end
    end
    if isempty(deg)
        info.reason = why; X = zeros(0, n); return
    end
end
info.degrees = deg; info.bezout = prod(deg);
if info.bezout > o.max_paths
    info.reason = sprintf('Bezout number %d > max_paths %d', info.bezout, o.max_paths); X = zeros(0, n); return
end
info.applies = true;
DE = @(Y) bkx_cauchy_jac(E, Y, min(16, max(deg) + 1));
if ~isempty(Ji)
    % rational model: the exact Jacobian is used when it agrees with the numerical one at random points
    try
        Jn = DE(Yr); Je = DEexact(Yr);
        if all(isfinite(Je(:))) && max(abs(Je(:) - Jn(:))) <= 1e-6 * max(abs(Jn(:))), DE = @DEexact; end
    catch
    end
end
Yf = bkx_track_all(E, DE, deg, rs);
info.finite_solutions = size(Yf, 1);
Xa = Yf .* sc.';
real_ = all(abs(imag(Xa)) <= 1e-7 * (abs(real(Xa)) + sc.'), 2);
X = zeros(0, n);
for k = find(real_).'
    x = real(Xa(k, :)).';
    % a root of the original equations? The test is made on the original equations with a residual
    % relative to the size of their terms (a fixed limit on the residual of the scaled polynomial would
    % drop real states with very large values). An end point that is not accurate enough is refined by
    % Newton on the original equations: it then joins its accurate copy below, or is kept when it is the
    % only copy of that steady state. The same steps as in bifkit.py.
    if ~all(isfinite(x)), continue; end
    try
        u = [bkx_zof(sys, x); bkx_lof(sys, lam)];
        ok = bkx_converged(sys, u, [], 1e-7);
        if ~ok
            z = bkx_newton_fixed(sys, u(1:end-1), u(end));
            if ~isempty(z), x = bkx_xof(sys, z); ok = true; end
        end
    catch
        ok = false;
    end
    if ~ok || ~bkx_physical(sys, x, lam), continue; end
    if isempty(X) || all(sqrt(sum(((X - x.') ./ sc.').^2, 2)) > 1e-6), X(end+1, :) = x.'; end %#ok<AGROW>
end
end

function V = numer_values(fi, Xc, lam)
% values of the numerators of all equations at the states Xc (n x K, complex)
V = complex(zeros(numel(fi), size(Xc, 2)));
for i = 1:numel(fi), V(i, :) = fi{i}(Xc, lam) + 0 * Xc(1, :); end
end

function deg = bkx_degrees(E, n, rs)
% total degree of each equation from Taylor coefficients on circles of several radii (1.3 up to
% 1e5 in scaled coordinates), confirmed on a second line. A rational term such as a Hill function
% (x/J)^m/(1+(x/J)^m) with J much larger than the typical state looks polynomial on a small
% circle; its poles lie inside the larger circles, where the coefficients no longer terminate,
% so such models are correctly reported as not polynomial.
a = randn(1, n) + 1i * randn(1, n); b = randn(1, n) + 1i * randn(1, n); b = b / norm(b);
deg = [];
N = 32; d = zeros(1, 0);
for R = [1.3, 40, 2000, 1e5]
    s = R * exp(2i * pi * (0:N-1).' / N);
    V = E(a + s .* b);
    if any(~isfinite(V(:))), return; end
    cf = abs(fft(V, [], 1) / N);                     % |c_k| R^k: size of each term on the circle
    dR = zeros(1, size(V, 2));
    for i = 1:size(V, 2)
        big = find(cf(:, i) > 1e-9 * max(cf(:, i)));
        dR(i) = max(big) - 1;
        if dR(i) > 12, return; end
    end
    if isempty(d), d = dR; else, d = max(d, dR); end
end
d = max(d, 1);
a2 = randn(1, n) + 1i * randn(1, n); b2 = randn(1, n) + 1i * randn(1, n);
for i = 1:numel(d)
    ss = linspace(-1.5, 1.5, d(i) + 4).' + 0.3i;
    v = E(a2 + ss .* b2); v = v(:, i);
    p = vander(ss(1:d(i)+1)) \ v(1:d(i)+1);
    if max(abs(polyval(p, ss(d(i)+2:end)) - v(d(i)+2:end))) > 1e-6 * (max(abs(v)) + 1e-300), return; end
end
deg = d;
end

function J = bkx_cauchy_jac(E, Y, M)
% Jacobian of a polynomial map at complex points by Cauchy averages on circles of M points: exact
% (no truncation error) when every variable appears with degree < M + 1, so M = max degree + 1
% suffices, K x n x n
if nargin < 3, M = 16; end
[K, n] = size(Y); wk = exp(2i * pi * (0:M-1) / M);
r = 0.5 * (1 + abs(Y));                                % K x n radii
Yb = repmat(Y, M * n, 1);                              % stacked: (j, k) blocks of K rows
for j = 1:n
    for k = 1:M
        rows = ((j - 1) * M + (k - 1)) * K + (1:K);
        Yb(rows, j) = Y(:, j) + r(:, j) * wk(k);
    end
end
V = E(Yb);
J = zeros(K, n, n);
for j = 1:n
    acc = zeros(K, size(V, 2));
    for k = 1:M
        rows = ((j - 1) * M + (k - 1)) * K + (1:K);
        acc = acc + V(rows, :) * conj(wk(k));
    end
    J(:, :, j) = acc / M ./ r(:, j);
end
end

function Yf = bkx_track_all(E, DE, deg, rs)
% all paths of H = (1-t) gamma (y^d - 1) + t E(y) at once (RK4 predictor, Newton corrector,
% guard against path jumping, adaptive steps)
n = numel(deg); d = deg(:).';
grids = cell(1, n);
for i = 1:n, grids{i} = exp(2i * pi * (0:d(i)-1) / d(i)); end
G = cell(1, n); [G{:}] = ndgrid(grids{:});
Y = zeros(numel(G{1}), n);
for i = 1:n, Y(:, i) = G{i}(:); end
Pn = size(Y, 1);
gamma = exp(2i * pi * rand);
t = zeros(Pn, 1); h = 0.02 * ones(Pn, 1); active = true(Pn, 1);
usepage = exist('pagemldivide', 'builtin') == 5 || exist('pagemldivide', 'file') == 2;
    function Hy = Hjac(Yp, tp)
        Jt = DE(Yp); K = size(Yp, 1);
        Hy = zeros(K, n, n);
        for i = 1:n
            Hy(:, i, i) = (1 - tp) .* gamma .* d(i) .* Yp(:, i) .^ (d(i) - 1);
        end
        Hy = Hy + tp .* Jt;
    end
    function v = Hval(Yp, tp)
        v = (1 - tp) .* gamma .* (Yp .^ d - 1) + tp .* E(Yp);
    end
    function dy = solve_batch(A, b)
        K = size(b, 1);
        if usepage                                    % MATLAB R2022a+: all paths in one call
            dy = reshape(pagemldivide(permute(A, [2 3 1]), permute(b, [2 3 1])), n, K).';
            return
        end
        dy = zeros(K, n);
        for q = 1:K, dy(q, :) = (reshape(A(q, :, :), n, n) \ b(q, :).').'; end
    end
    function k = ydot(Yp, tp)
        Ht = E(Yp) - gamma .* (Yp .^ d - 1);
        k = -solve_batch(Hjac(Yp, tp), Ht);
    end
wst = warning('off', 'all');
for it = 1:6000
    a = find(active);
    if isempty(a), break; end
    ya = Y(a, :); ta = t(a); ha = min(h(a), 1 - ta);
    k1 = ydot(ya, ta); k2 = ydot(ya + 0.5 * ha .* k1, ta + 0.5 * ha);
    k3 = ydot(ya + 0.5 * ha .* k2, ta + 0.5 * ha); k4 = ydot(ya + ha .* k3, ta + ha);
    yp = ya + ha / 6 .* (k1 + 2 * k2 + 2 * k3 + k4); tn = ta + ha;
    stepl = sqrt(sum(abs(yp - ya).^2, 2)) + 1e-14 * (1 + sqrt(sum(abs(ya).^2, 2)));
    first = [];
    for c = 1:3
        dy = solve_batch(Hjac(yp, tn), Hval(yp, tn));
        if isempty(first), first = sqrt(sum(abs(dy).^2, 2)); end
        yp = yp - dy;
    end
    ny = sqrt(sum(abs(yp).^2, 2));
    nrm = sqrt(sum(abs(dy).^2, 2)) ./ (1 + ny);
    ok = all(isfinite(yp), 2) & isfinite(nrm) & nrm < 1e-9 & first < 0.1 * stepl + 1e-10 * (1 + ny);
    Y(a(ok), :) = yp(ok, :); t(a(ok)) = tn(ok);
    h(a(ok)) = min(h(a(ok)) * 1.4, 0.05); h(a(~ok)) = h(a(~ok)) * 0.5;
    big = sqrt(sum(abs(Y).^2, 2)) > 1e13;
    active = active & ~(t >= 1 - 1e-14 | big | h < 1e-14);
end
fin = t >= 1 - 1e-14 & sqrt(sum(abs(Y).^2, 2)) < 1e13;
Yf = Y(fin, :);
for c = 1:6
    if isempty(Yf), break; end
    Yn = Yf - solve_batch(DE(Yf), E(Yf));
    okf = all(isfinite(Yn), 2); Yf(okf, :) = Yn(okf, :);
end
warning(wst);
end
