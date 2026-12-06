# Reproduction of Xu, Zhu, Lou & Wu (2026) with Python bifkit

Paper: Y. Xu, Z. Zhu, Y. Lou, J. Wu, "Isolas Dynamics: A Potential Mechanism Underlying DNA Damage
Repair", *J. Dyn. Diff. Equat.* (2026), doi:10.1007/s10884-025-10471-1.
(The project file of this name was titled "Isolas of limit cycles and birhythmicity induced by
cooperative feedback in a glycolysis model", but its content is this p53 paper.)

Models:
- `p53_model2()` in `p53_common.py` is system (1) with parameter set (6).
- `p53_model3()` is system (11) with parameter set (12). It uses the conservation [Atm] + [Atm-p] = 50, so pass `constraints=["w"]` to `bk.bifurcation`.

## How to run

```
python run_all.py          compute (resumable) + all figures; no path to edit
python run_all.py plots    only the figures
python isola_variety.py    independent check of the isola variety, eq. (5), by Newton's method (no bifkit computation)
```

The compute scripts and their outputs:

| Script | What it computes |
|---|---|
| `fig4_compute.py` | Cycle branches in γ3 at 11 values of α0, and the Hopf locus |
| `fig35689_compute.py` | Figures 3, 5, 6, 8 and 9 |
| `refine_compute.py` | Finer scans near the codimension-2 points, and a densely traced α0 = 0.052 isola |

- Results (pickle files) go to `python/data/p53_isolas/p53_study/`.
- The `figN_plot.py` scripts read that folder and write the PNGs to `python/figures/p53_isolas/p53_study/` and the event tables to the data folder.
- `fig7_phase_portraits.py` computes and plots Fig 7 in one step.
- Every script saves its console output in `python/logs/p53_isolas/p53_study/`.
- The MATLAB version of this study is in `matlab/examples/p53_isolas/` (same scripts, same settings).

## Does bifkit find all the isolas?

| Isola | Paper | bifkit | Agreement |
|---|---|---|---|
| Isolas of equilibria in α0, α1 = 2, γ3 = 0.05…0.09 (Fig 5b) | 5 nested isolas, each with SN1, SN2, a subcritical HB | 5 closed branches labelled "isola (2 folds)", HB with l1 > 0 | All 15 events to 6 digits |
| Isolas of limit cycles in γ3, α0 = 0.052, 0.053, 0.054 (Fig 4b) | 3 nested cycle isolas | 3 closed cycle branches, found automatically from simulations (no Hopf point on them) | LPC at γ3 = 0.009624/0.07992, 0.01491/0.06806, 0.02331/0.05342 |
| Floquet multipliers at A and B (Fig 4b) | 1.36144 (unstable), 0.0413680 (stable) | 1.36149, 0.0413843 | 4 digits |
| Isola of cycles exists for 0.0516 < α0 < 0.0545 | yes | max of Hopf locus α0 = 0.05161; cycle isola at 0.054, none at 0.0545 | yes |
| Isolas of equilibria in α0, 3D model, k5 = 0.4 (Fig 9c, 9d) | semi-stable isola (z = 49.91) and unstable isola (z = 14.19) | both, plus the stable simple branch | All 6 events to 6 digits |
| k5 = 0.461867 (Fig 9) | SN 9.98191e-4, 3.82770e-2, HB 1.37009e-3 | 9.98191e-4, 0.038277, 1.37009e-3 | exact |
| Deformed isola in k5 (Fig 8) | SN 0.142865 (×2), 0.595511, HB 0.586391 | same at α0 = 0.038222 (not the stated 0.4) | exact |
| Isola variety, eq. (5) (Fig 3b) | analytic curve | bifkit's α0 diagrams on a 6 × 8 grid: isolas exactly inside the predicted region; Newton's method on the defining equations (`isola_variety`) gives the same curve | yes |

So bifkit finds every isola in the paper:
- The isolas of equilibria come from its seeding by simulation and deflated Newton.
- The isolas of limit cycles come from simulations that keep oscillating, continued with `bk.limit_cycles` (via `bk._more_cycles`).

Two changes were made to bifkit for the cycle isolas:
- `bk.limit_cycles` now recognises a cycle branch that comes back to its starting orbit after two folds of cycles. It traces it once and ends with `'closed isola of cycles'`. Before, it went round the isola until the step budget ran out.
- `bk._more_cycles` now tries one oscillating simulation per parameter value. Slowly damped foci give false oscillation flags at small γ3. These now fail quickly instead of using up the attempts before the real cycle is reached.
- Also, `res.oscillations` records the final relative amplitude (`amp`).
- A step on which a Floquet multiplier crosses +1 without a fold of cycles is rejected. This stops the continuation jumping between the close stable and unstable sides of an isola.
- A branch that passes a fold of cycles a second time stops ("branch retraces itself").
- A branch from a Hopf point stops where its amplitude dips to zero next to another Hopf point.
- The same three guards are in the MATLAB `bk_limit_cycles`.

## Figure by figure

### Fig 3a
With the stated set (6), α1 = 3, the α0-diagrams at γ3 = 0.095 and 0.105 are a single Z-shaped hysteresis, not a mushroom with two loops.
- HB1 is supercritical and HB2 subcritical, as the paper says.
- At α1 = 2.3 the diagram is S-shaped plus an isola.

### Fig 3b
- The curve of eq. (5) is drawn. Its tip at (γ3, α1) = (0.331, 2.92) is where the isola region closes.
- bifkit's classification on a grid agrees with the curve: isolas lie between the two branches, and the diagram is Z-shaped above the upper branch.
- At small γ3 the far fold of the isola lies beyond α0 = 100, so bifkit labels those points "detached".

### Fig 4
- (a) Hopf locus. GH2 is at γ3 ≈ 0.151, α0 ≈ 0.0457 (from the sign change of l1); the paper has 0.1526 and 0.04563.
- (a) The folds of cycles (SNLC) form the dome above the Hopf locus, with its centre near γ3 ≈ 0.036, α0 ≈ 0.0545.
- l1 stays positive down to γ3 = 5e-5. The left end of the SNLC crosses γ3 = 0 for α0 < 0.0505, so bifkit does not see GH1, which the paper puts at γ3 = 1.46e-4.
- (b) The three nested isolas.

### Fig 5
- (a) and (b) agree exactly (see `fig5_events.txt` in the data folder).
- (c) Fold loci for α1 = 1.5 and α1 = 2. The isola centres are at γ3 ≈ 0.077 and ≈ 0.14, consistent with eq. (5): 0.0770 and 0.1405.

### Fig 6
The fold and Hopf loci in (α0, α2), compared with the paper (`fig6_codim2.txt` in the data folder):

| Point | bifkit (α0, α2) | Paper (α0, α2) |
|---|---|---|
| GH1 | (0.026794, 3.3624) | (0.0268135, 3.36347) |
| GH2 | (0.041463, 1.9365) | (0.0414581, 1.93607) |
| BT2 | α2 between 3.40 and 3.42 | 3.41721 |
| CP | α2 between 3.60 and 3.62 | 3.61787 |
| BT1 | α2 ≈ 12.8–12.9, α0 ≈ 0.172 | (0.1738, 12.94) |

Near BT1 the scan cannot resolve the Hopf point from the fold. The homoclinic and SNLC curves of Fig 6 were not computed.

### Fig 7
Phase portraits (nullclines, classified equilibria, simulated trajectories, stable cycles in green) at six points chosen from bifkit's census of equilibria:
- an unstable focus with a stable cycle;
- a stable focus;
- two stable nodes and a saddle;
- a stable cycle coexisting with a stable node;
- two stable nodes at α2 = 3.5;
- a monostable node.

### Fig 8
The listed SN and HB coordinates are reproduced exactly at α0 = 0.038222, not at the stated α0 = 0.4. The diagrams for α0 = 0.1, 0.4 and 1 show the "tails" growing with α0.

### Fig 9
- (a) and (b) are the fold and Hopf loci in (α0, k5). They run between the ATM folds at k5 = 0.142865 and 0.618175 and pass through the paper's DSN1–4 and ZH1, 2. All Hopf points are subcritical, as in the paper.
- (c) and (d): α0-diagrams at k5 = 0.4 and k5 = 0.461867.
- Because z does not depend on x or y, the isolas at different z are copies of the 2D isola with the effective production rate α0·z.
