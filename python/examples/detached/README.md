# Sixteen examples of detached branches

Each model has a one-parameter diagram with a branch that is not connected to the main branch: an
**isola** (a closed curve of steady states, D01, D02, D04-D10) or a **detached branch** that starts at
a fold and leaves the range (D03, D11, D12, D13: detached bistability). Such branches cannot be reached by
continuing from the main branch; bifkit finds them by seeding (Theory manual, Section 3.4). The same
sixteen models, written the same way, are in Python (`python/examples/detached/`) and MATLAB
(`matlab/examples/detached/`).

| ID | Model | Parameter (range) | Folds (independent value) | Source |
|---|---|---|---|---|
| D01 | isola normal form x' = mu - x^2 - lam^2 | lam (-2, 2) | -1, 1 (exact) | Golubitsky & Schaeffer (1985) |
| D02 | winged cusp x' = -(x^3 + b x + a + lam^2), a = -1, b = -3 | lam (-3, 3) | -sqrt(3), sqrt(3) (exact) | Golubitsky & Schaeffer (1985) |
| D03 | imperfect pitchfork x' = lam x - x^3 + e, e = 0.1 | lam (-1, 2) | 3 (e/2)^(2/3) = 0.40716 (exact) | Golubitsky & Schaeffer (1985) |
| D04 | cubic autocatalysis A + 2B -> 3B with catalyst decay B -> C, CSTR | residence time tau (1, 100) | 7.6393, 52.361 (exact) | Gray & Scott (1983) |
| D05 | as D04 with catalyst in the feed (b0 = 0.01) | tau (1, 100) | 7.0086, 57.073 | Gray & Scott (1983) |
| D06 | as D04 with the uncatalysed step A -> B (ku = 0.001) | tau (1, 100) | 7.5116, 60.297 | Gray, Scott & Gray (1984) |
| D07 | first-order exothermic reaction in a cooled CSTR, heat removal proportional to residence time | Damkohler number Da (0.001, 1) | 0.0036207, 0.17764 | Uppal, Ray & Poore (1976) |
| D08 | toggle switch (Hill model) with the Hill exponent as parameter | d (1, 100) | 37.772, 63.954 | Kepley, Mischaikow & Queirolo (2023), Fig. 5 right |
| D09 | mutual inhibition of two genes, both activated by the signal (ppMI, OR gate): isola | S (1, 1000) | 46.606, 124.23 | Das & Barik (2023) |
| D10 | as D09, other parameters: inverted isola | S (0.1, 100) | 1.4897, 6.4016 | Das & Barik (2023) |
| D11 | Hill autocatalysis p' = alpha p^2/(1+p^2) - p (saddle-node example of the source) | alpha (0.01, 3) | 2 (exact: alpha = p + 1/p, minimum at p = 1) | Sriram (2026) |
| D12 | mutual inhibition p1' = alpha/(1+p2^4) - p1, p2' = beta alpha/(1+p1^4) - p2 with beta = 1.1 (beta = 1 is the pitchfork example of the source) | alpha (0.01, 3) | 1.16707 | modified from Sriram (2026): new parameter beta in the equation of p2 |
| D13 | transcritical example p' = alpha p/(1+p) - p of the source (its Supporting Information, Fig. 2) with a constant flux h = -0.05 added (our modification) | alpha (0.01, 3) | 0.60279, 1.49721 (exact: 1 - h -/+ 2 sqrt(-h)) | modified from Sriram (2026): new term +h |
| D14 | SNTC (LP > BP) x' = s x + x^2 - x^3 of the source (S32, S51) with a new term +h, h = -0.01 | s (-0.5, 0.5) | -0.230371 | modified from Harika & Sriram (2026): new term +h |
| D15 | SNTC (LP < BP) x' = s x - x^2 - x^3 (S52) with +h, h = 0.01 | s (-0.5, 0.5) | -0.230371 | modified from Harika & Sriram (2026): new term +h |
| D16 | SNPF x' = s x - x^3 + x^5 (S54, S55) with +h, h = 0.01 | s (-0.5, 0.5) | 0.08683, 0.235907, 0.264193 | modified from Harika & Sriram (2026): new term +h |

"Independent value": from the exact formula (D01-D04) or from a dense count of the steady states
along the parameter (one-variable reduction, bisection on the change of the count), computed without
bifkit (D11 exact; D12 from the one-variable reduction p2 = beta alpha/(1+p1^4) used in the source). Every script prints PASS when bifkit's folds agree with these values to a relative 10^-3.

**Parameter values.** D01-D03 are the textbook normal forms. D04-D06 use the dimensionless
equations of the sources with k2 = 0.05 (below 1/16, where the isola exists). D07 uses the
dimensionless equations of the source with gamma = 20, B = 14, beta = 10 Da and coolant temperature
x_c = -1, chosen here to give an isola. D08 uses the parameter vector of the source,
(l12, d12, gamma2, l21, d21) = (0.6470, 0.3279, 0.9445, 0.5301, 0.3908). D09 and D10 use the ppMI
equations of the source (Equations 2-3 there) with parameter values found here by random search in
the ranges of that paper; they are not the values of its Table S5.

**D11 and D12** come from the saddle-node and pitchfork examples of the source. In D11 the state p = 0 exists for every alpha and the second stable state appears at a fold that is not connected to it (detached bistability). The source's pitchfork example is the symmetric toggle (beta = 1); with unequal production (beta = 1.1, chosen here) the pitchfork breaks into a main branch and a detached branch with one fold, as in D03.

**D13** is the transcritical example of the source with a constant flux h added (our modification). With h = 0 the branches p = 0 and p = alpha - 1 cross at alpha = 1. Any h different from 0 separates them: for h > 0 into two branches without folds (only one with p > 0); for h < 0 (a constant loss) into two branches with a fold each, and the branch with p > 0 starts at a fold at alpha = 1 - h + 2 sqrt(-h), detached from everything else.

**Two groups.** D01-D11 are published models whose equations were not changed (only parameter values
were chosen where the source gives none); D11 is the saddle-node example of Sriram (2026), used as
published. D12-D16 come from our own papers with a changed equation (new parameter beta in D12, new
term +h in D13-D16). For D12-D16 the
scripts draw two panels, the published equation and the modified one, and print both diagrams.

**Also here:** `embed_matcont.m` (MATLAB): D14-D16, published and modified, continued in MatCont from one
simulated steady state (as in EMBED) and from bifkit's exported starting points (MATLAB only, as MatCont is a MATLAB program); `jce_lhs.py` /
`jce_lhs.m`: a Latin-hypercube study of D11-D13 in published and modified form, with the classification
of every sample (30 samples per study, seed 1, in both languages; tables in `data/detached/jce_lhs/`, figure
`figures/detached/jce_lhs/jce_lhs_summary.png` of each language).

**D08 needs a smaller step.** Its isola lies within 7 % of the main branch, closer than the default
continuation step, so the default run treats its seeds as points of the main branch and misses it.
`ds_max = 0.01` (Python `bifurcation(..., ds_max=0.01)`, MATLAB `'ds_max', 0.01`) finds it. This is a
limitation of seeding for non-polynomial models (Theory manual, Section 3.4).

**Run.** Python: `python run_all_detached.py` (all, with the two gallery pictures) or `python d04_gray_scott_isola.py` (one).
MATLAB: open `d04_gray_scott_isola.m` and press Run, or run `run_all_detached.m`. Figures are written
to `python/figures/detached/<example>/` and `matlab/figures/detached/<example>/`, the console output to
`logs/detached/<example>/`.

## References
- Golubitsky M, Schaeffer DG (1985). *Singularities and Groups in Bifurcation Theory*, Vol. I. Springer, New York (isola, winged cusp, imperfect pitchfork: Chapters III-IV).
- Gray P, Scott SK (1983). Autocatalytic reactions in the isothermal, continuous stirred tank reactor: isolas and other forms of multistability. *Chem. Eng. Sci.* 38:29-43. doi:10.1016/0009-2509(83)80132-8
- Gray BF, Scott SK, Gray P (1984). Multiplicity for isothermal autocatalytic reactions in open systems. Influence of reversibility and detailed balance. *J. Chem. Soc., Faraday Trans. 1* 80:3409-3417. doi:10.1039/F19848003409
- Uppal A, Ray WH, Poore AB (1976). The classification of the dynamic behavior of continuous stirred tank reactors: influence of reactor residence time. *Chem. Eng. Sci.* 31:205-214. doi:10.1016/0009-2509(76)85058-0
- Kepley S, Mischaikow K, Queirolo E (2023). Global analysis of regulatory network dynamics: equilibria and saddle-node bifurcations. arXiv:2204.13739
- Sriram K (2026). Graphical analysis of ordinary differential equations in biochemical kinetics: a pedagogical framework for stability and bifurcations. *J. Chem. Educ.* 103:5574-5585. doi:10.1021/acs.jchemed.6c00316
- Harika GL, Sriram K (2026). EMBED: ensemble MATCONT-based detection and classification of bifurcations in dual phosphorylation-dephosphorylation reaction networks. *ACS Omega* 11(38):57307-57331. doi:10.1021/acsomega.6c05467
- Das S, Barik D (2023). Origin, heterogeneity, and interconversion of noncanonical bistable switches from the positive feedback loops under dual signaling. *iScience* 26:106379. doi:10.1016/j.isci.2023.106379
