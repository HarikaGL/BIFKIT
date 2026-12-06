function [typ, info] = bkx_cycle_end(res, cy)
%BKX_CYCLE_END  How a branch of limit cycles ends. When the period diverges the cycle collides
%   with an equilibrium; the two codimension-1 cases are told apart by
%     geometry : SNIPER (SNIC) - the orbit meets a saddle-node (fold, LP) of equilibria that
%                appears ON the cycle at the end value; saddle-loop (homoclinic, SLC) - the orbit
%                meets a saddle that already exists (no fold there);
%     scaling  : SNIPER  T ~ a (lam_end - lam)^(-1/2);  homoclinic  T ~ -(1/lambda_u) ln(lam_end - lam).
%   typ: 'SNIPER' | 'homoclinic (saddle-loop, SLC)' | 'Hopf-Hopf connection' (a branch from a Hopf
%   point that ends at another Hopf point) | 'Hopf point' (a branch started from a simulated cycle
%   that ends at a Hopf point) | '' (no infinite-period end)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
typ = '';
info = struct('lam_end', NaN, 'lam_end_sniper', NaN, 'lam_end_homoclinic', NaN, 'r2_sniper', NaN, 'r2_homoclinic', NaN, 'alpha', NaN, ...
              'nearest_equilibrium', '', 'distance', NaN, 'fold_on_cycle', false, 'basis', '');
m = numel(cy.lam);
if m < 2, return; end
if ~isempty(strfind(cy.end, 'amplitude returned'))
    % a branch that started at a Hopf point and ends at another one connects two Hopf points;
    % a branch that started from a simulated cycle only ends at a Hopf point
    if isfield(cy, 'hopf') && isfield(cy.hopf, 'kind') && strcmp(cy.hopf.kind, 'HB'), typ = 'Hopf-Hopf connection'; else, typ = 'Hopf point'; end
    info.basis = 'amplitude'; return
end
T = cy.period;
% the period counts as still growing only when each of the last steps raises it by more than the
% accuracy of a computed cycle (changes below 1e-7 of the period are numerical noise)
grow = m >= 6 && all(diff(T(end-4:end)) > 1e-7 * T(end));
infinite = ~isempty(strfind(cy.end, 'period >')) || (grow && T(end) > 5 * T(1)) || ...
           (grow && T(end) > 2 * T(1) && ~isempty(strfind(cy.end, 'stalled')));   % the same factor as in bifkit.py; a fold or saddle on the cycle is still required below
if ~infinite || m < 6, return; end
% ---- period scaling: fit both laws with the end value lam_end as unknown
K = min(15, m); idx = (m - K + 1):m;
L = cy.lam(idx); TT = T(idx);
dirn = sign(L(end) - L(end-1)); if dirn == 0, dirn = 1; end
span = max(abs(L(end) - L(1)), 1e-9 * max(1, abs(L(end))));
best = [-inf, -inf]; bestL = [NaN NaN]; alpha = NaN;
for d = logspace(-6, 3, 600) * span
    Linf = L(end) + dirn * d; D = abs(Linf - L);
    r_sn = r2fit(D.^(-0.5), TT); r_hc = r2fit(-log(D), TT);
    if r_sn > best(1), best(1) = r_sn; bestL(1) = Linf; end
    if r_hc > best(2), best(2) = r_hc; bestL(2) = Linf; end
end
info.r2_sniper = best(1); info.r2_homoclinic = best(2);
info.lam_end_sniper = bestL(1); info.lam_end_homoclinic = bestL(2);
Dsn = abs(bestL(1) - L); pp = polyfit(log(Dsn), log(TT), 1); alpha = pp(1); info.alpha = alpha;
% ---- geometry: equilibria at the last parameter value, distance to the last orbit (scaled coords)
lamF = cy.lam(end); X = cy.final_orbit{3};
sys = res.sys;
sc = max(max(X, [], 1) - min(X, [], 1), 1e-6 * max(max(abs(X), [], 1), 1e-12));   % orbit extent per variable
Zo = X ./ sc;
diam = max(max(Zo, [], 1) - min(Zo, [], 1)) + 1e-12;
eqs = zeros(0, res.sys.n); kinds = {};
for b = res.branches
    for i = 1:numel(b.lam) - 1
        a = b.lam(i); c = b.lam(i+1);
        if (a - lamF) * (c - lamF) <= 0 && a ~= c
            t = (lamF - a) / (c - a);
            eqs(end+1, :) = (1 - t) * b.x(i, :) + t * b.x(i+1, :); %#ok<AGROW>
        end
    end
end
dist = inf(size(eqs, 1), 1);
for k = 1:size(eqs, 1)
    ze = eqs(k, :) ./ sc;
    dist(k) = min(sqrt(sum((Zo - ze).^2, 2))) / diam;
    ev = bkx_stability(sys, eqs(k, :)', lamF);
    rp = real(ev);                    % all eigenvalues, so a saddle-focus counts as a saddle
    if any(rp > 0) && any(rp < 0), kinds{k} = 'saddle'; %#ok<AGROW>
    elseif all(real(ev) < 0), kinds{k} = 'stable'; %#ok<AGROW>
    else, kinds{k} = 'unstable'; end %#ok<AGROW>
end
fold_near = false;
lamE = bestL(1); if best(2) > best(1), lamE = bestL(2); end
info.lam_end = lamE;
% "at the end value": within 1e-3 of the parameter range, measured on the axis of the diagram
% (the logarithm of the parameter when the diagram uses a logarithmic parameter axis)
logax = logical(sys.loglam) && res.lam_range(1) > 0;
if logax, tolL = max(5 * gap(lamE, lamF, logax), 1e-3 * log(res.lam_range(2) / res.lam_range(1)));
else, tolL = max(5 * gap(lamE, lamF, logax), 1e-3 * diff(res.lam_range)); end
for e = res.events
    if strcmp(e.kind, 'LP') && gap(e.lam, lamE, logax) < tolL && bkx_physical(sys, e.x', e.lam)
        dlp = min(sqrt(sum((Zo - e.x ./ sc).^2, 2))) / diam;
        if dlp < 0.15, fold_near = true; end
    end
end
info.fold_on_cycle = fold_near;
if ~isempty(dist)
    [info.distance, kk] = min(dist); info.nearest_equilibrium = kinds{kk};
end
lp_near = false;                      % any fold of equilibria at the extrapolated end value
for e = res.events
    if strcmp(e.kind, 'LP') && gap(e.lam, bestL(1), logax) < tolL && bkx_physical(sys, e.x', e.lam), lp_near = true; end
end
saddle_near = ~isempty(dist) && strcmp(info.nearest_equilibrium, 'saddle');
if fold_near
    typ = 'SNIPER'; info.basis = 'a fold of equilibria lies on the cycle at the end value';
elseif saddle_near && info.distance < 0.15
    typ = 'homoclinic (saddle-loop, SLC)'; info.basis = 'the cycle touches an existing saddle, no fold there';
elseif saddle_near && info.distance < 0.3 && best(2) > best(1) + 1e-3
    typ = 'homoclinic (saddle-loop, SLC)'; info.basis = 'period scaling -ln(lam_end - lam), saddle close to the cycle';
elseif lp_near && best(1) > best(2) + 1e-3 && alpha > -0.75 && alpha < -0.3
    typ = 'SNIPER'; info.basis = 'period scaling (lam_end - lam)^(-1/2), fold of equilibria at the end value';
else
    % no saddle or fold on/near the cycle (e.g. a canard explosion, where the period grows but
    % stays finite): not an infinite-period (global) bifurcation
    typ = ''; info.basis = 'period grew, but no saddle or fold of equilibria is near the cycle';
end
end

function r2 = r2fit(xv, yv)
A = [xv(:), ones(numel(xv), 1)];
if any(~isfinite(A(:))), r2 = -inf; return; end
c = A \ yv(:); r = yv(:) - A * c;
r2 = 1 - sum(r.^2) / max(sum((yv(:) - mean(yv)).^2), 1e-300);
end

function d = gap(u, v, logax)
% distance of two parameter values on the axis of the diagram
if logax && u > 0 && v > 0, d = abs(log(u / v)); else, d = abs(u - v); end
end
