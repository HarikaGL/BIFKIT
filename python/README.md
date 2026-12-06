# BIFKIT: steady-state bifurcation diagrams for any ODE model (Python)

You type the equations, or load an XPPAUT `.ode` file or an SBML file. You then name the parameter to vary and its range. bifkit returns:

- every steady-state branch it can reach in that range, including detached branches and isolas;
- the stability of each point;
- limit points (LP), Hopf points (HB, with their period and first Lyapunov coefficient: super- or subcritical) and branch points (BP, with automatic branch switching);
- periodic orbits continued from Hopf points: min/max of every variable, period, Floquet stability, folds of cycles, period doubling and torus points;
- for models with a reflection symmetry: symmetry-breaking pitchforks (super/subcritical) versus folds, and symmetric versus symmetry-breaking Hopf points;
- the parameter windows with two or more stable states;
- a plain-language description of the diagram (S-shaped, irreversible, mushroom, isola, ...);
- plots and CSV files.

You do not derive anything model-specific. Everything is computed from the equations themselves.

## Folders
```
python/
  bifkit/       the toolbox: bifkit.py (with python/ on the path: import bifkit as bk)
  templates/    TEMPLATE_my_model.py, TEMPLATE_lhs.py: copy one to start your own model
  examples/     tutorial, gallery, lhs_tutorial, detached, autophagy, dual_phosphorylation, p53_isolas, models
  benchmarks/   mapk
  tests/
  Jupyter_Notebooks/   28 notebooks that run the examples (see INDEX.md there)
  run_all.py    runs everything, block by block     check_outputs.py   lists missing output files
```
Every script writes into `python/data/`, `python/figures/` and `python/logs/`, in the folder `<group>/<example>/`
(created when needed), and saves its console output there. Start a script of your own with
```python
EX = bk.example("my_models", "my_first_model")      # EX.data, EX.figures, EX.logs; EX.file("data", "x.csv")
```

## Installation and first run
```
pip install .                                # installs bifkit and its requirements (numpy, scipy, sympy, matplotlib, threadpoolctl, openpyxl)
pip install jupyter ipykernel ipympl                       # for the notebooks in Jupyter_Notebooks/ (or: pip install -e ".[notebooks]")
python tests/test_bifkit.py                  # 59 checks against known answers (6 min on the 64-core test server; longer on a laptop)
python run_all.py --list                     # the blocks and their scripts
python run_all.py 2 3                        # tutorial steps and the gallery of diagrams
```
The scripts of the package also run without `pip install`: each one puts the folder `python/` on the path by
itself. `RUN_STEPS.md` in the top folder lists all blocks.

Results cross between the two implementations: a `save_file` ending in `.mat` is written as a
MATLAB v7 file (`bk.save_result`), so a Python study loads in MATLAB with a plain
`load`; any other extension is pickled. The MATLAB side writes its `.mat` files through
`bkx_save` (MATLAB v7 format). A result of `bk.bifurcation` and a cycle branch can be saved with `pickle`.

## Figures
`bk.savefig(fig, EX)` saves a figure by the rules of the package: PNG at 500 dpi (figures wider than a journal
page: 3400 pixels wide), no title, panel letters (a), (b), ... on figures with several panels, and one legend
below the plot that lists only the items shown. `bk.phase_portrait(res, "x", "y", lam)` draws the phase plane (options `logx`, `logy`: logarithmic axes)
at one parameter value (trajectories, steady states, nullclines, limit cycle).

## 1. Give the model, in any of three ways

**Text, one statement per line.** This format is similar to XPP.
```python
import bifkit as bk
model = bk.Model.from_text("""
H(x,K,n) = x^n/(K^n + x^n)          # user function
free = Etot - C                     # intermediate quantity (definition)
S' = k0 - k1*S*free + km1*C
C' = k1*S*free - (km1 + k2)*C
par k0=1, k1=2, km1=1, k2=0.5, Etot=3
init S=0.1, C=0
aux ratio = C/Etot                  # extra output that can be plotted
""")
```
**An XPPAUT file.** It is read case-insensitively, as XPP does.

The reader handles:
- equations written as `x'=` or `dx/dt=`, and initial values as `x(0)=`;
- `par`, `param`, `number` and `init` lines;
- `aux` outputs, fixed definitions, user functions and comments.

`@` options are ignored.
```python
model = bk.Model.from_xpp("pone_xppaut_HSP90.ode")
```
**An SBML file** (Level 2 or 3, for example from BioModels). No extra package is needed.
```python
model = bk.Model.from_sbml("BIOMD0000000010.xml")
print(bk.sbml_to_text("BIOMD0000000010.xml"))     # the translated model, to read or edit
```
Species keep their SBML ids; reaction rates become definitions `v_<reaction id>`; local
parameters become `<reaction id>_<parameter id>`. Read: species (concentration or amount),
reactions, compartments, global and local parameters, assignment and rate rules, initial
assignments, function definitions, `piecewise`, conversion factors. Refused with a message:
events (`events="ignore"` drops them), algebraic rules, `delay`, time `t` in the equations,
fast reactions, compartments that change size, variable stoichiometry, SBML Level 1.
See `SBML_IMPORT.md` for details and the tests.

**Python dicts.**
```python
model = bk.Model(equations={"x": "mu*x - x**3", "y": "-y + x**2"},
                 parameters={"mu": 0.5}, initial={"x": 0, "y": 0},
                 definitions={}, auxiliary={}, functions={"f": (["x", "k"], "x/(k+x)")})
```

## 2. One call
```python
res = bk.bifurcation(model, "kstress", (0.001, 1.5),
                     parameters={"k2": 0.038},              # optional overrides for this run
                     constraints=["mk3", "pp5", "hsf1", "hse"])   # optional: must stay >= 0
res.summary()                 # branches, refined LP/HB/BP, windows, shape
res.plot("hsp90cl")           # any variable, definition or aux output; logx=True for log axis
res.events_table()            # list of dicts
res.windows()                 # [(lo, hi, number of stable states), ...]
res.to_csv("run.csv")         # all points + run_events.csv
```
In the plots, blue is stable and red dashed is unstable. Grey dotted marks non-physical states: a negative concentration, or a violated constraint. Black dots are LPs, magenta squares HBs and green triangles BPs.

Command line (for XPP users):
```
python -m bifkit model.ode --par kstress --range 0 1.5 --plot hsp90cl hsf1s --set k2=0.038 --constraints mk3,pp5
```

## 3. Extras
```python
bk.orbit_diagram(model, "b", np.linspace(2, 3.5, 30), "x")          # max/min of sustained oscillations
pts = bk.two_parameter_scan(model, "s", (0, 1), "b1", np.linspace(1, 2, 11), n_jobs=4)
bk.plot_two_parameter(pts, "s", "b1")                               # LP / HB loci (cusps, isola births)
t, X = bk.simulate(model, t_end=1e4, parameters={"kstress": 0.5})
```

### Conserved totals as the bifurcation parameter
Declare a linear conserved quantity with `total` and use its name as the parameter:
```
total ATotal = A + Ap + App + AK + ApK + AppP + ApP
par ATotal=1
```
The starting states are projected onto the conservation manifold for each value of the total.

### Exhaustive steady states (polynomial / mass-action models)
For a polynomial or rational model, `bifurcation` finds every physical steady state at each grid value of the parameter, by homotopy continuation, and starts continuation from each one. The default is `exhaustive="auto"`. This means a physical branch that crosses a grid value cannot be missed, even when it is detached from the main curve. The search is not complete for non-physical states (a negative concentration, or a violated constraint): the non-physical part of a physical branch is followed and drawn grey, but a branch that is non-physical everywhere is found only from chance starting points and is not drawn unless `show_nonphysical="all"` is given to `plot`.

```python
r = bk.bifurcation(model, "ATOT", (1e-2, 1e4))       # exhaustive="auto"
r.root_check          # [(lam, states found by homotopy, of which on traced branches), ...]
bk.steady_states_at(r, 500.0)                         # all physical steady states at one value
r.shapes("x2")[1]     # 'main: S-shaped' | 'main: Z-shaped' | 'main: S+Z (mushroom)' | 'detached: 1 fold (detached bistability)' | 'isola (2 folds)' ...
```
The homotopy follows all Bézout-many complex solution paths at once, starting from y_i^d_i = 1. If the model is not polynomial (a non-integer Hill exponent, exp, ...), or the Bézout number exceeds `max_paths` (4096), bifkit falls back to simulation plus deflated Newton seeding, and `r.exhaustive` is False.

On 300 LHS parameter sets of the distributive dual futile cycle (MAPK), checked against the exact Wang–Sontag parametrisation:
- 300/300 fold sets and 131/131 detached branches correct; 299/300 classes equal (in the other set the folds are at the same place and only the name of the class differs).

### Hopf criticality and limit cycles
```python
r = bk.bifurcation(model, "ATotal", (0.01, 30))
hb = [e for e in r.events if e.kind == "HB"][0]
print(hb.info["l1"], hb.info["criticality"])        # l1 < 0 supercritical, l1 > 0 subcritical
cy = bk.limit_cycles(r, hb)                         # periodic-orbit branch from the Hopf point
ax = r.plot("A00"); cy.plot(r, "A00", ax=ax)        # min/max envelope, solid = stable cycles
cy.period, cy.stable, cy.events                     # LPC (fold of cycles), PD, NS
```
`limit_cycles` uses single shooting with the monodromy matrix from the variational equations, a phase condition, and pseudo-arclength continuation in (initial point, period, parameter). It stops when the period exceeds `t_max_factor` times the Hopf period, which means the cycle is approaching a homoclinic, heteroclinic or SNIC orbit.

How the cycle branch ends is classified automatically, by the same rules as the MATLAB version:
```python
cy.end_type, cy.end_info["lam_end"], cy.end_info["basis"]   # 'SNIPER' | 'homoclinic (saddle-loop, SLC)' | ...
c = bk.classify(r, [cy])            # codimension-1 class of the whole diagram, as bk_classify in MATLAB
c["label"], c["counts"], c["events"], c["shape_label"]    # e.g. 'LP+HB_sub+LPC+SNIPER', events with locations
```
- **SNIPER:** a fold of equilibria lies on the cycle at the end value, and the period scales as (λ_end − λ)^(−1/2).
- **Homoclinic (SLC):** the cycle touches an existing saddle, and the period scales as −ln(λ_end − λ).
- **Neither (empty end type):** the period grows but no saddle or fold is near the cycle, for example in a canard explosion.

`classify` counts LP, HB_super, HB_sub, BP_pitchfork, BP_transcritical, LPC, PD, NS, SNIPER and HOM in the physical part of the range, and HB_unknown / BP_unknown for a Hopf or branch point whose type could not be determined (first Lyapunov coefficient zero or not computed; side of the new branch not decided). It labels a diagram with none of them `non-singular`.

### Symmetry
```python
swap = {"A00": "A11", "A01": "A10", "K": "P", ...}      # the reflection, as variable swaps
bk.check_symmetry(model, swap, parameters)              # ~1e-16 means it really is a symmetry
for d in bk.symmetry_analysis(r, swap): print(d["event"], d["lam"], d["classification"])
bk.spatiotemporal_symmetry(model, swap, t, X)           # (1/2, small) means x(t+T/2) = sigma x(t)
```
At a symmetric state the Jacobian commutes with the swap, so every critical eigenvector is either symmetric or antisymmetric. A zero eigenvalue with an antisymmetric eigenvector is a symmetry-breaking pitchfork; with a symmetric one, it is a fold inside the symmetric subspace. A Hopf pair with a symmetric eigenvector gives symmetric oscillations; with an antisymmetric one it gives oscillations where the mirror partner is half a period behind.

### Worked example: Ramesh & Krishnan (eLife 2021) symmetry breaking in multisite phosphorylation
`examples/dual_phosphorylation/` has three files (the same example is in `matlab/examples/dual_phosphorylation/`):
- `models.py`: the models of Appendix 1, with the Appendix 2 parameter sets.
- `dual_phosphorylation.py`: Figures 2 and 3 and the Appendix figures, with the invariants and the Hopf analysis.
- `appendix1_symbolic.py`: the sympy factorisation (K − P)·g = 0 behind the invariants.

The diagrams are computed by following the steady-state curves (`exhaustive=False`, seconds per diagram).
`python dual_phosphorylation.py --verify` computes every diagram a second way as well, with the homotopy
search for all steady states at 12 values of the parameter (15 to 30 minutes per diagram for the models with
14 and 16 variables), and writes the comparison of the two ways to `dual_phosphorylation_verify.txt`.
`--cycles` also computes the limit cycles. MATLAB: `verify = true` and `compute_cycles = true`.

### Parallel parameter studies (Latin hypercube)
```python
spec = [("gab", (1, 100), "lin"), ("Jab", (380, 8600), "log"), ("nab", (1, 10), "int")]
out = bk.lhs_classify(model, "S", (0.01, 1000), spec, n_samples=1000, seed=1, n_jobs=8,
                      csv_file="lhs.csv", save_file="lhs.pkl")
out.classes, out.class_counts
```
- `n_jobs` worker processes (`-1` = all cores); results do not depend on `n_jobs`.
- The design (`bk.lhs`) uses the same portable generator as MATLAB's `bk_lhs`: sample *i* is the same parameter set in Python and MATLAB.
- Blocks for separate sessions or cluster jobs: `indices=range(k, n + 1, K)`, `save_file=...`; join with `bk.lhs_merge("part*.pkl")`.
- CSV files have the same columns as MATLAB's `bk_lhs_to_csv`.
- On Windows/macOS put the call under `if __name__ == "__main__":`.

### Export to AUTO-07P
```python
info = bk.to_auto(model, "ppm", res, second="gab", directory="auto_run")
# then, in AUTO-07P's environment:  cd auto_run && python3 ppm_auto.py
```
Writes `ppm.f90` (right-hand side and analytic Jacobian), `c.ppm` (constants with parnames/unames), `ppm_starts.json` (one start per branch, isolas flagged) and the driver `ppm_auto.py`. The driver continues every branch bifkit found (an isola once around), the first fold in (parameter, second), and the cycles of the first Hopf point.


## 4. Main options of `bifurcation`
| option | default | meaning |
|---|---|---|
| `parameters` | `{}` | parameter values for this run |
| `initial` | model `init` | starting state for simulations; also sets the totals of conservation laws |
| `positive` | auto (`True` if all initial values are ≥ 0) | states are concentrations, so negative states count as non-physical |
| `constraints` | `None` | definitions or expressions that must be ≥ 0 (e.g. free species); `"definitions"` uses all of them |
| `log_parameter` | auto | continue in log(parameter); used when 0 < min and max/min > 100 |
| `n_grid`, `n_starts`, `n_roots` | 12, 20, 6 | seeding effort: parameter values, random starts and distinct roots per value |
| `extra_seeds` | `None` | list of `(parameter value, state)` pairs to start from, e.g. a state you know |
| `ds_max`, `max_steps` | 0.1, 6000 | continuation step size and length limits |
| `sim_budget` | none (inf) | optional time cap in seconds for the simulation seeds; off by default so that results are the same on every machine (the number of simulations is fixed by `n_grid` and `n_sim_starts`) |

## 5. How it works
1. **Parsing.** sympy parses the equations, substitutes the definitions, and builds an exact Jacobian.
2. **Conservation laws.** Laws with `c·f ≡ 0` are found automatically. Each one replaces one equation by `c·x = total`. Stability is computed on the conservation manifold.
3. **Seeds.**
   - Simulations from several initial states on a parameter grid. These stop when the system is steady, oscillating or blowing up, or when a time budget runs out.
   - Deflated Newton (Farrell et al. 2015) from many random starts at each grid value. This finds several distinct roots per value, including unstable ones and roots on isolas.
   - The second branch at every branch point.
4. **Continuation.** Every seed not already on a known branch is followed in both directions by pseudo-arclength continuation. It works in z = asinh(x/s), which behaves like log x for concentrations spread over many decades and like x near 0, so signed variables also work. It detects:
   - closed curves (isolas);
   - when it is retracing its own path;
   - when it leaves the parameter range.
5. **Events.** Events are refined by bisection on the curve itself:
   - **LP:** the parameter component of the tangent changes sign.
   - **HB:** two eigenvalues cross the imaginary axis.
   - **BP:** the determinant of the bordered Jacobian changes sign.

## 6. Limits (read before relying on a result)
- **Coverage.**
  - Connected branches are always followed completely.
  - For polynomial or rational models, homotopy seeding finds every branch that crosses one of the `n_grid` parameter values. Only an isola lying entirely between two neighbouring grid values can still be missed, so raise `n_grid` for a finer net.
  - For other models, a detached branch or isola is found only if a simulation or a random Newton start converges onto it. Raise `n_starts` and `n_grid`, or pass a known state in `extra_seeds`.
- **Oscillations.** `limit_cycles` uses single shooting. That works well for moderate periods but can stall on very stiff relaxation or canard orbits; this happens with FitzHugh–Nagumo at small ε. For such cases, use `orbit_diagram`, which simulates the system and shows stable cycles only, or AUTO's collocation method.
- **Smoothness.** The right-hand sides should be smooth. `heav`, `min`, `max` and `abs` are accepted but can create corners where Newton's method struggles. The step functions `floor`, `ceil` and `mod` (`mod(a, b) = a - b*floor(a/b)`) are accepted too; their derivative is taken as 0 away from the jumps, and a diagram is not defined at a jump.

## 7. Tests (`tests/test_bifkit.py`, 59 checks)
| model | checked against |
|---|---|
| positive-feedback switch | analytic folds |
| pitchfork | branch point at 0 |
| Brusselator | Hopf at b = 1 + a²; phase portrait (steady state at b = 1.5 and 2.5, limit cycle at b = 2.5); a saved and loaded result |
| FitzHugh–Nagumo | both analytic Hopf points |
| conserved autocatalytic switch | conservation law found; analytic fold |
| Barik's ppMISA: mushroom, isola, inverted isola, inverted mushroom | exact contour folds; isolas found |
| HSP90 from the original XPP file: Fig 7, Fig 8B, Fig 11 | exact inverse-method folds, Hopf point and isola |
| Hopf normal form (σ = −1 and σ = +0.5) | l1 = σ; cycle radius √μ; Floquet stability |
| two real eigenvalues crossing 0 together; planar Tyson 1991 model (SBML) | no false Hopf point; Hopf points 0.364066 and 1.462589; no torus (NS) event (as `matlab/tests/check_hopf_ns_fix.m`) |
| Ramesh & Krishnan Fig 2A (ordered DSP) | equivariance; supercritical symmetry-breaking pitchfork; invariant Ap = 0.375 |
| a variable named `__lam__` | it is not mixed up with the bifurcation parameter (dx/dt and AUTO export) |
