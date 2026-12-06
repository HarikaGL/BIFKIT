function r = ppm_inverse(v, varargin)
%PPM_INVERSE  Inverse ("S as output") steady-state analysis of the ppMISA network.
%   The bifurcation parameter S is not stepped. Every steady state satisfies f(B; S) = 0 with B
%   in the bounded box b0 = gb0/gmb <= B <= b1 = (gb0+gbs+gba+gbb)/gmb (f > 0 below b0, f < 0
%   above b1). The whole steady-state set is therefore the zero curve of f in the (log B, log S)
%   plane, traced in one pass over a wide S range (closed curves are isolas, so detached
%   branches cannot be missed). Folds are where df/dB = 0 on the curve; each is solved to
%   machine precision by Newton's method on (f, df/dB) = 0. Stable states are the zeros with
%   df/dB < 0.
%   r = ppm_inverse(v)
%   r = ppm_inverse(v, 'Srange', [0.01 1000], 'nB', 1500, 'nS', 2000, 'jump_thr', 4)
%   r fields: folds ([S B] of every fold found, sorted by S), SN (folds inside Srange),
% curves (struct array: S, B, stable, closed), sig, name, seconds, stableAt (handle)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('Srange', [0.01 1000], 'nB', 1500, 'nS', 2000, 'jump_thr', 4, 'Sfactor', 3), varargin{:});
t0 = tic;
c = num2cell(v(:)'); [~, ~, ~, gb0, gbs, gba, gbb] = c{1:7}; gmb = v(19);
b0 = gb0 / gmb; b1 = (gb0 + gbs + gba + gbb) / gmb;
f = @(B, S) ppm_force(B, S, v);
lB = linspace(log(b0 * (1 - 1e-9)), log(b1 * (1 + 1e-9)), o.nB);
lS = linspace(log(o.Srange(1) / 10), log(o.Srange(2) * o.Sfactor), o.nS);
[LB, LS] = meshgrid(lB, lS);
G = f(exp(LB), exp(LS));
C = contourc(lB, lS, G, [0 0]);
curves = struct('S', {}, 'B', {}, 'stable', {}, 'closed', {});
folds = zeros(0, 2);
k = 1;
while k < size(C, 2)
    n = C(2, k); Lc = C(:, k+1:k+n); k = k + n + 1;
    if n < 3, continue; end
    Bc = exp(Lc(1, :)); Sc = exp(Lc(2, :));
    [~, d] = f(Bc, Sc);
    curves(end+1) = struct('S', Sc, 'B', Bc, 'stable', d < 0, 'closed', norm(Lc(:, 1) - Lc(:, end)) < 1e-9); %#ok<AGROW>
    for i = find(sign(d(1:end-1)) ~= sign(d(2:end)))
        w = d(i) / (d(i) - d(i+1));
        z = fold_newton([Lc(1, i) * (1 - w) + Lc(1, i+1) * w; Lc(2, i) * (1 - w) + Lc(2, i+1) * w], f);
        if ~any(isnan(z)), folds(end+1, :) = [exp(z(2)), exp(z(1))]; end %#ok<AGROW>
    end
end
folds = sortrows(folds, 1);
if ~isempty(folds)                                % a fold crossing two contour pieces counts once
    keep = [true; any(abs(diff(log(folds), 1, 1)) > 1e-7, 2)];
    folds = folds(keep, :);
end
Bgrid = exp(linspace(log(b0 * (1 - 1e-9)), log(b1 * (1 + 1e-9)), 6000));
stableAt = @(S) stable_states(f, S, Bgrid);
r.folds = folds;
r.SN = folds(folds(:, 1) > o.Srange(1) & folds(:, 1) <= o.Srange(2), 1)';
r.curves = curves;
r.sig = ppm_signature(r.SN, stableAt, o.Srange, o.jump_thr);
r.name = ppm_name(r.sig);
r.stableAt = stableAt;
r.seconds = toc(t0);
end

function z = fold_newton(z, f)
% Newton on g(lnB, lnS) = [f; df/dB * B] = 0 with a finite-difference Jacobian
g = @(z) gfun(z, f);
for it = 1:40
    gz = g(z); h = 1e-7;
    J = [(g(z + [h; 0]) - gz) / h, (g(z + [0; h]) - gz) / h];
    dz = -J \ gz;
    if any(~isfinite(dz)), z = [NaN; NaN]; return; end
    z = z + dz;
    if norm(dz) < 1e-13, break; end
end
if norm(g(z)) > 1e-6 * (1 + abs(f(exp(z(1)), 0))), z = [NaN; NaN]; end
end

function y = gfun(z, f)
[a, b] = f(exp(z(1)), exp(z(2)));
y = [a; b * exp(z(1))];
end

function Bs = stable_states(f, S, Bgrid)
% zeros of f(.; S) with df/dB < 0 (f changes sign from + to -), linearly interpolated
y = f(Bgrid, S);
i = find(y(1:end-1) > 0 & y(2:end) <= 0);
Bs = Bgrid(i) + (Bgrid(i+1) - Bgrid(i)) .* y(i) ./ (y(i) - y(i+1));
end
