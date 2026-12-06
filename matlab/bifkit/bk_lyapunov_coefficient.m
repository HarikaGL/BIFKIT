function [l1, w, q, p] = bk_lyapunov_coefficient(sys, x, lam)
%BK_LYAPUNOV_COEFFICIENT  First Lyapunov coefficient at a Hopf point (Kuznetsov, Elements of Applied Bifurcation Theory, 2nd ed., eq. (5.62)), on
%   the conservation manifold x = x* + N y, scaled so that the Cartesian normal form with cubic
%   coefficient s and frequency w gives l1 = s/w (only the sign is coordinate independent).
%   l1 < 0: supercritical (stable small cycles); l1 > 0: subcritical (unstable small cycles).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
num = sys.num; N = sys.N; x = x(:);
J = bk_J(num, x, lam);
A = N' * J * N;
scale = max(abs(x), sys.typ);
scale(scale < 1e-9) = 1;          % absolute floor of the difference-step scale (Hopf point at 0)
    function D = Jdir(xx, v)        % derivative of J along the real direction v
        h = 1e-4 / max(max(abs(v) ./ scale), 1e-300);
        D = (bk_J(num, xx + h * v, lam) - bk_J(num, xx - h * v, lam)) / (2 * h);
    end
    function o = Bfull(xx, u, v)    % D^2 f(xx)[u, v] for complex u, v
        o = Jdir(xx, real(v)) * u;
        if any(imag(v) ~= 0), o = o + 1i * (Jdir(xx, imag(v)) * u); end
    end
    function o = B(u, v)
        o = N' * Bfull(x, N * u, N * v);
    end
    function o = C3(u, v, ww)
        Wf = N * ww; o = zeros(numel(x), 1);
        parts = {real(Wf), imag(Wf)}; facs = [1, 1i];
        for kk = 1:2
            pt = parts{kk};
            if all(pt == 0), continue; end
            h = 1e-3 / max(max(abs(pt) ./ scale), 1e-300);
            o = o + facs(kk) * (Bfull(x + h * pt, N * u, N * v) - Bfull(x - h * pt, N * u, N * v)) / (2 * h);
        end
        o = N' * o;
    end
[V, D] = eig(A); ev = diag(D);
cand = find(imag(ev) > 1e-12);
if isempty(cand), l1 = NaN; w = NaN; q = []; p = []; return; end
[~, kk] = min(abs(real(ev(cand)))); k = cand(kk);
w = imag(ev(k));
q = V(:, k) / norm(V(:, k));
[W, Dl] = eig(A.'); evl = diag(Dl);
[~, kl] = min(abs(evl - (-1i * w)));
p = W(:, kl);
p = p / conj(p' * q);                      % <p, q> = p^H q = 1
n = size(A, 1);
h11 = A \ B(q, conj(q));
h20 = (2i * w * eye(n) - A) \ B(q, q);
term = p' * C3(q, q, conj(q)) - 2 * (p' * B(q, h11)) + p' * B(conj(q), h20);
l1 = real(term) / (4 * w);
end
