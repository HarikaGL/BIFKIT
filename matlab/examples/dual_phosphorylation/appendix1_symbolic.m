%% Appendix 1 of Ramesh & Krishnan (eLife 2021) done symbolically (needs the Symbolic Math Toolbox).
%
% How the symmetry is exploited
%   1. Every enzyme-substrate complex obeys a linear ODE, so at steady state it is an explicit function
%      of free substrate and free enzyme (C = c*S*E with c = kb/(kub + kcat) for distributive steps).
%   2. Substituting those, the substrate balances are linear in the free substrates for fixed free
%      enzymes: all substrates follow from ONE reference substrate and the free enzymes.
%   3. Now the enzyme conservation laws carry the information. The symmetry pairs enzyme totals
%      (KTotal = PTotal for Case 1 and Case 3). Their difference, written in free enzyme and the
%      reference substrate, must vanish, and with the symmetric rate constants it FACTORISES:
%                    (K - P) * g(S_ref, K, P) = 0.
%      K = P is the symmetric branch. Asymmetric states (K ~= P) need g = 0, and g turns out to fix a
%      substrate concentration (or a sum) at a value that depends only on rate constants: the invariant
%      (absolute concentration robustness). Positivity of that invariant gives the necessary condition.
%   4. The pitchfork is where the two families meet: the asymmetric family (g = 0) reaches K = P.
%
% The same calculation as appendix1_symbolic.py of the Python version. The Command Window output is saved
% in matlab/logs/dual_phosphorylation/appendix1_symbolic/.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('dual_phosphorylation', 'appendix1_symbolic');
if isempty(ver('symbolic'))
    fprintf('appendix1_symbolic needs the Symbolic Math Toolbox, which is not installed: nothing computed\n');
    bk_runreport('appendix1_symbolic');
    return
end

% solve() divides by combinations of rate constants (for example k1 - k2) and would warn that the solution
% holds only where these are not zero; that condition is the subject of the text printed below
ws = warning('off', 'symbolic:solve:warnIfParams');

%% ordered DSP (Fig 2A), Case 1: A <-> App, K <-> P
syms A Ap App AK ApK AppP ApP K P positive
syms k1 k2 k3 k4 kb1 kb2 kb3 kb4 kub1 kub2 kub3 kub4 positive
fA    = -kb1*A*K + kub1*AK + k4*ApP;
fAp   = -kb2*Ap*K - kb4*Ap*P + k1*AK + kub2*ApK + kub4*ApP + k3*AppP;
fApp  = -kb3*App*P + k2*ApK + kub3*AppP;
fAK   = kb1*A*K - (kub1 + k1)*AK;
fApK  = kb2*Ap*K - (kub2 + k2)*ApK;
fAppP = kb3*App*P - (kub3 + k3)*AppP;
fApP  = kb4*Ap*P - (kub4 + k4)*ApP;
% step 1: the complexes from their own equations
cs = solve([fAK == 0, fApK == 0, fAppP == 0, fApP == 0], [AK, ApK, AppP, ApP]);
cx = [AK, ApK, AppP, ApP]; cv = [cs.AK, cs.ApK, cs.AppP, cs.ApP];
% step 2: the substrates A and App from two of the three substrate balances (one is redundant),
%         in terms of the reference substrate Ap and the free enzymes
eqs = subs([fA, fAp, fApp], cx, cv);
ss = solve([eqs(1) == 0, eqs(3) == 0], [A, App]);
% step 3: difference of the enzyme totals with the symmetric constants of Case 1
T1 = subs(K + AK + ApK, cx, cv); T2 = subs(P + AppP + ApP, cx, cv);
d = subs(T1 - T2, [A, App], [ss.A, ss.App]);
d = subs(d, [k3, k4, kb3, kb4, kub3, kub4], [k1, k2, kb1, kb2, kub1, kub2]);
[num, den] = numden(simplify(d));
fac = factor(num);
fprintf('\n=== Ordered DSP, common K and P, Case 1 (A <-> App, K <-> P)\n');
fprintf('  KTotal - PTotal at steady state, symmetric constants imposed:\n    (%s) / (%s)\n', char(prod(fac)), char(factor_text(den)));
symf = sym(1); g = sym(1);
for f = fac
    if isAlways(subs(f, P, K) == 0, 'Unknown', 'false'), symf = symf * f;        % vanishes for K = P
    elseif has(f, Ap), g = g * f; end                                             % contains the reference substrate
end
fprintf('  symmetric-branch factor : %s\n', char(symf));
fprintf('  asymmetric condition g=0: %s\n', char(g));
syms c2 positive
inv = solve(g == 0, Ap);
fprintf('  invariant Ap = %s   with c2 = kb2/(kub2 + k2)   -> positive only if k2 > k1 (necessary condition)\n', ...
        char(simplify(subs(inv, kb2, c2 * (kub2 + k2)))));
fprintf('  Fig 2A numbers (k1 = 0.1, k2 = 0.5, other constants 1): Ap = %.15g\n', ...
        double(subs(inv, [k1, k2, kb2, kub2], [0.1, 0.5, 1, 1])));

%% random system 1, Case 3 (Fig 3A): A00 <-> A11, A01 <-> A10, K <-> P [BIFKIT]
% Step 1 done by hand to keep the expressions small: every complex at steady state is C = c*S*E,
% c_i = kb_i/(kub_i + k_i) (K path) and d_i = ab_i/(aub_i + a_i) (alternative path).
% Case 3 symmetry: a1 = k3, a2 = k4, a3 = k1, a4 = k2 and d1 = c3, d2 = c4, d3 = c1, d4 = c2.
syms A00 A01 A10 A11 positive
syms c1 c3 c4 positive
a1 = k3; a2 = k4; a3 = k1; a4 = k2;
d1 = c3; d2 = c4; d3 = c1; d4 = c2;
% complexes: A00K1 (k1), A01K (k2), A11P1 (k3), A01P (k4), A00K2 (a1), A10K (a2), A11P2 (a3), A10P (a4)
A00K1 = c1*A00*K; A01K = c2*A01*K; A11P1 = c3*A11*P; A01P = c4*A01*P;
A00K2 = d1*A00*K; A10K = d2*A10*K; A11P2 = d3*A11*P; A10P = d4*A10*P;
% step 2: substrate balances (net flux = catalytic flux) at steady state
bal = [-k1*A00K1 - a1*A00K2 + k4*A01P + a4*A10P, ...        % A00
        k1*A00K1 - k2*A01K - k4*A01P + k3*A11P1, ...        % A01
        a1*A00K2 - a2*A10K - a4*A10P + a3*A11P2];           % A10
s2 = solve(bal == 0, [A00, A01, A10]);
KT = K + A00K1 + A01K + A00K2 + A10K;
PT = P + A11P1 + A01P + A11P2 + A10P;
d = simplify(subs(KT - PT, [A00, A01, A10], [s2.A00, s2.A01, s2.A10]));
[num, ~] = numden(d);
fac = factor(num);
g = sym(1); symf = sym(1);
for f = fac
    if isAlways(subs(f, P, K) == 0, 'Unknown', 'false'), symf = symf * f;
    elseif has(f, A11), g = g * f; end
end
fprintf('\n=== Random system 1, common K and P, Case 3 (A00<->A11, A01<->A10, K<->P)\n');
fprintf('  KTotal - PTotal at steady state factorises; symmetric factor: %s\n', char(symf));
fprintf('  asymmetric condition g = 0 with g = %s\n', char(collect(expand(g), A11)));
A11g = solve(g == 0, A11);
inv = factor_text(simplify(subs(s2.A01 + s2.A10, A11, A11g)));
fprintf('  A01 + A10 on the asymmetric family: %s   <- K and P cancel: an invariant\n', char(inv));
paper = (-c1*c2*k1*k2 - c3*c4*k3*k4) / ((((-c1 - c3)*k4 + c1*k1)*k2 + c3*k3*k4)*c4*c2);
fprintf('  identical to the expression of the article: %d\n', isAlways(simplify(inv - paper) == 0, 'Unknown', 'false'));
vars = [k1, k2, k3, k4, c1, c2, c3, c4]; vals = [100, 2, 0.01, 20, 100/101, 1/3, 100/1.01, 0.1/21];
fprintf('  Fig 3A numbers: A01 + A10 = %.16g\n', double(subs(inv, vars, vals)));
fprintf('  positivity (denominator sign) -> necessary condition c3*k4*(k2 - k3) - c1*k2*(k1 - k4) > 0: %.16g\n', ...
        double(subs(c3*k4*(k2 - k3) - c1*k2*(k1 - k4), vars, vals)));
warning(ws);                                          % the warning setting as it was
bk_runreport('appendix1_symbolic');

function e = factor_text(e)
% the expression written as a product of its factors (numerator and denominator separately)
[n, d] = numden(e);
e = prod(factor(n)) / prod(factor(d));
end
