%% Independent check of the isola variety of system (1) of Xu et al. (2026): points where an isola is born
%  (F = 0, det J = 0, w^T dF/dalpha0 = 0 with w the left null vector of J), solved by Newton's method
%  from a grid of starting points for each alpha1. Compared with eq. (5) of the article.
%  Plain MATLAB (no toolbox, no bifkit computation): it checks the isolas that bifkit finds in another way.
%  The same check as isola_variety.py of the Python version.
%  The Command Window output is saved in matlab/logs/p53_isolas/isola_variety/.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'isola_variety');
A1S = [1.2 1.5 1.6 2.0 2.4 2.8];
for a1 = A1S
    rows = zeros(0, 4);
    for x0 = [1 2 3]
        for y0 = linspace(1.6, 30, 60)
            for g30 = [0.02 0.05 0.1 0.15 0.25]
                [u, ok] = iv_newton(@(u) iv_eqs(u, a1), [x0; y0; (0.01 * y0 + 0.0016) * x0; g30]);
                if ok && all(u > 0), rows(end + 1, :) = round(u' * 1e5) / 1e5; end %#ok<SAGROW>
            end
        end
    end
    rows = sortrows(unique(rows, 'rows'), 4);
    for i = 1:size(rows, 1)
        fprintf('a1=%.2f  x=%.5f y=%.5f a0=%.5f g3=%.5f\n', a1, rows(i, :));
    end
end
% eq. (5): gamma3 at given alpha1 on the curve of the article [BIFKIT]
y = linspace(sqrt(2) + 1e-9, 40, 200000);
A1 = 13.1447 * y.^5 ./ ((y.^2 + 2).^2.25 .* (y.^2 - 0.285714).^0.75);
G3 = 5.75082 * (y.^2 - 2) .* (y.^2 - 0.285714).^0.25 ./ (y.^2 + 2).^2.25;
for a1 = A1S
    s = find(diff(sign(A1 - a1)) ~= 0);
    fprintf('eq.(5) a1=%.2f: g3 = %s, y = %s\n', a1, strtrim(sprintf('%.5f ', G3(s))), strtrim(sprintf('%.4f ', y(s))));
end
bk_runreport(EX.run);

function r = iv_eqs(u, a1)
% the four equations in u = (x, y, alpha0, gamma3); parameter set (6)
g1 = 0.01; g2 = 0.0016; k1 = 4; a2 = 2.5; k2 = 2;
x = u(1); y = u(2); a0 = u(3); g3 = u(4);
F = [a0 - g1*x*y - g2*x; a1*x^4/(k1 + x^4) - a2*x*y/(k2 + y^2) - g3*y];
gx = 4*a1*k1*x^3/(k1 + x^4)^2 - a2*y/(k2 + y^2);
gy = a2*x*(y^2 - k2)/(k2 + y^2)^2 - g3;
A = [-g1*y - g2, -g1*x; gx, gy];
% w = (-A(2,1), A(1,1)) gives w^T A = (0, det A): the left null vector where det A = 0;
% dF/dalpha0 = (1, 0), so the third condition w^T dF/dalpha0 = 0 is -A(2,1) = 0
r = [F; det(A); -A(2, 1)];
end

function [u, ok] = iv_newton(fun, u)
% Newton's method with a finite-difference Jacobian and step halving; ok: residual below 1e-10
ok = false;
for it = 1:200
    r = fun(u); nr = norm(r);
    if ~isfinite(nr), return; end
    if max(abs(r)) < 1e-12, break; end
    Jm = zeros(4);
    for k = 1:4
        h = 1e-7 * max(abs(u(k)), 1e-3); up = u; up(k) = up(k) + h; um = u; um(k) = um(k) - h;
        Jm(:, k) = (fun(up) - fun(um)) / (2 * h);
    end
    if rcond(Jm) < 1e-14, return; end
    du = -Jm \ r; t = 1; better = false;
    for half = 1:30
        un = u + t * du; rn = fun(un);
        if all(isfinite(rn)) && norm(rn) < nr, better = true; break; end
        t = t / 2;
    end
    if ~better, break; end
    u = un;
end
ok = max(abs(fun(u))) < 1e-10;
end
