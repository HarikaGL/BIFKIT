"""
Appendix 1 of Ramesh & Krishnan (eLife 2021) done symbolically with sympy.

How the symmetry is exploited
-----------------------------
1. Every enzyme-substrate complex obeys a linear ODE, so at steady state it is an explicit
   function of free substrate and free enzyme (C = c*S*E with c = kb/(kub + kcat) for
   distributive steps; processive intermediates are linear in their parent complex).
2. Substituting those, the substrate balances are linear in the free substrates for fixed free
   enzymes: all substrates follow from ONE reference substrate and the free enzymes.
3. Now the enzyme conservation laws carry the information. The symmetry pairs enzyme totals
   (KTotal = PTotal for Case 1/3; K1Total = K2Total for Case 2). Their difference, written in
   free enzyme and the reference substrate, must vanish, and with the symmetric rate constants it
   FACTORISES:
                 (K - P) * g(S_ref, K, P) = 0.
   K = P is the symmetric branch. Asymmetric states (K != P) need g = 0, and g turns out to fix
   a substrate concentration (or a sum) at a value that depends only on rate constants: the
   invariant (absolute concentration robustness). Positivity of that invariant gives the
   necessary condition; sufficiency follows by rebuilding all other species from it and showing
   they are positive.
4. The pitchfork is where the two families meet: the asymmetric family (g = 0) reaches K = P.

Run:  python appendix1_symbolic.py     (console output saved in python/logs/dual_phosphorylation/appendix1_symbolic/)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import sympy as sp
import bifkit as bk


def complexes_and_reduction(odes, complexes, substrates, ref, enzymes):
    """Steady state: complexes from their own ODEs, then non-reference substrates from the
    substrate ODEs. Returns dict of substitutions in terms of (ref, enzymes)."""
    csol = sp.solve([odes[c] for c in complexes], complexes, dict=True)[0]
    others = [s for s in substrates if s != ref]
    eqs = [sp.together(odes[s].subs(csol)) for s in substrates]
    sol = None
    for drop in range(len(eqs)):                      # one substrate balance is redundant
        trial = [e for i, e in enumerate(eqs) if i != drop]
        sol = sp.solve(trial, others, dict=True)
        if sol:
            sol = sol[0]
            break
    sub = {k: sp.simplify(v) for k, v in sol.items()}
    full = {c: sp.simplify(v.subs(sub)) for c, v in csol.items()}
    full.update(sub)
    return full


def analyse(title, odes, complexes, substrates, ref, enzyme_pair, totals_pair, sym_params, show=True):
    """enzyme_pair: the two free enzymes swapped by the symmetry, totals_pair: their totals as
    expressions in the variables (they are equal under the symmetry)."""
    E1, E2 = enzyme_pair
    sol = complexes_and_reduction(odes, complexes, substrates, ref, enzyme_pair)
    T1, T2 = [sp.together(t.subs(sol)) for t in totals_pair]
    diff = sp.factor(sp.together((T1 - T2).subs(sym_params)))
    print(f"\n=== {title}")
    print(f"  {totals_pair[0]} - {totals_pair[1]} at steady state, symmetric constants imposed:")
    print("   ", diff)
    num, den = sp.fraction(diff)
    fac = sp.factor_list(num)
    g = [f for f, _ in fac[1] if not f.has(E1 - E2) and sp.simplify(f.subs(E2, E1)) != 0]
    sym_factor = [f for f, _ in fac[1] if sp.simplify(f.subs(E2, E1)) == 0]
    print("  symmetric-branch factor :", sym_factor)
    print("  asymmetric condition g=0:", g)
    return sol, sym_factor, g


if __name__ == "__main__":
    EX = bk.example("dual_phosphorylation", "appendix1_symbolic")
    # ------------------------------------------------------------------ ordered DSP (Fig 2A) [BIFKIT]
    A, Ap, App, AK, ApK, AppP, ApP, K, P = sp.symbols("A Ap App AK ApK AppP ApP K P", positive=True)
    k1, k2, k3, k4 = sp.symbols("k1:5", positive=True)
    kb1, kb2, kb3, kb4, ku1, ku2, ku3, ku4 = sp.symbols("kb1:5 kub1:5", positive=True)
    odes = {
        A: -kb1*A*K + ku1*AK + k4*ApP,
        Ap: -kb2*Ap*K - kb4*Ap*P + k1*AK + ku2*ApK + ku4*ApP + k3*AppP,
        App: -kb3*App*P + k2*ApK + ku3*AppP,
        AK: kb1*A*K - (ku1 + k1)*AK, ApK: kb2*Ap*K - (ku2 + k2)*ApK,
        AppP: kb3*App*P - (ku3 + k3)*AppP, ApP: kb4*Ap*P - (ku4 + k4)*ApP}
    sym = {k3: k1, k4: k2, kb3: kb1, kb4: kb2, ku3: ku1, ku4: ku2}
    sol, sf, g = analyse("Ordered DSP, common K and P, Case 1 (A <-> App, K <-> P)", odes,
                         [AK, ApK, AppP, ApP], [A, Ap, App], Ap, (K, P),
                         (K + AK + ApK, P + AppP + ApP), sym)
    c2 = sp.Symbol("c2", positive=True)
    for gi in g:
        inv = sp.solve(gi, Ap)
        print("  invariant Ap =", [sp.simplify(i.subs(kb2, c2*(ku2 + k2))) for i in inv],
              "  with c2 = kb2/(kub2 + k2)   -> positive only if k2 > k1 (necessary condition)")
        val = [i.subs({k1: 0.1, k2: 0.5, kb2: 1, ku2: 1}) for i in inv]
        print("  Fig 2A numbers (k1 = 0.1, k2 = 0.5, other constants 1): Ap =", val)

    # ------------------------------------------------------------------ random system 1, Case 3 (Fig 3A)
    # Step 1 done by hand to keep expressions small: every complex at steady state is
    # C = c*S*E, c_i = kb_i/(kub_i + k_i) (K-path) and d_i = ab_i/(aub_i + a_i) (alternative path).
    # Case 3 symmetry: a1 = k3, a2 = k4, a3 = k1, a4 = k2 and d1 = c3, d2 = c4, d3 = c1, d4 = c2.
    A00, A01, A10, A11 = sp.symbols("A00 A01 A10 A11", positive=True)
    k1, k2, k3, k4 = sp.symbols("k1:5", positive=True)
    c1, c2, c3, c4 = sp.symbols("c1:5", positive=True)
    a1, a2, a3, a4 = k3, k4, k1, k2
    d1, d2, d3, d4 = c3, c4, c1, c2
    # complexes: A00K1 (k1), A01K (k2), A11P1 (k3), A01P (k4), A00K2 (a1), A10K (a2), A11P2 (a3), A10P (a4)
    cx = dict(A00K1=c1*A00*K, A01K=c2*A01*K, A11P1=c3*A11*P, A01P=c4*A01*P,
              A00K2=d1*A00*K, A10K=d2*A10*K, A11P2=d3*A11*P, A10P=d4*A10*P)
    # step 2: substrate balances (net flux = catalytic flux) at steady state
    bal = [-k1*cx["A00K1"] - a1*cx["A00K2"] + k4*cx["A01P"] + a4*cx["A10P"],            # A00
           k1*cx["A00K1"] - k2*cx["A01K"] - k4*cx["A01P"] + k3*cx["A11P1"],             # A01
           a1*cx["A00K2"] - a2*cx["A10K"] - a4*cx["A10P"] + a3*cx["A11P2"]]             # A10
    sol = sp.solve(bal, [A00, A01, A10], dict=True)[0]
    KT = K + cx["A00K1"] + cx["A01K"] + cx["A00K2"] + cx["A10K"]
    PT = P + cx["A11P1"] + cx["A01P"] + cx["A11P2"] + cx["A10P"]
    diff = sp.factor(sp.together((KT - PT).subs(sol)))
    num, den = sp.fraction(diff)
    facs = [f for f, _ in sp.factor_list(num)[1]]
    print("\n=== Random system 1, common K and P, Case 3 (A00<->A11, A01<->A10, K<->P)")
    print("  KTotal - PTotal at steady state factorises into:", facs)
    g = [f for f in facs if f.has(A11)][0]
    print("  symmetric factor: K - P;  asymmetric condition g = 0 with g =", sp.collect(sp.expand(g), A11))
    A11g = sp.solve(g, A11)[0]
    inv = sp.factor(sp.simplify((sol[A01] + sol[A10]).subs(A11, A11g)))
    print("  A01 + A10 on the asymmetric family:", inv, "  <- K and P cancel: an invariant")
    paper = (-c1*c2*k1*k2 - c3*c4*k3*k4) / ((((-c1 - c3)*k4 + c1*k1)*k2 + c3*k3*k4)*c4*c2)
    print("  identical to the paper's expression:", sp.simplify(inv - paper) == 0)
    v = {k1: 100, k2: 2, k3: 0.01, k4: 20, c1: 100/101, c2: 1/3, c3: 100/1.01, c4: 0.1/21}
    print("  Fig 3A numbers: A01 + A10 =", float(inv.subs(v)))
    print("  positivity (denominator sign) -> necessary condition c3*k4*(k2 - k3) - c1*k2*(k1 - k4) > 0:",
          float((c3*k4*(k2 - k3) - c1*k2*(k1 - k4)).subs(v)))
