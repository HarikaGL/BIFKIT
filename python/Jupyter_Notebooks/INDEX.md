# Jupyter notebooks: one per section of the Tutorials (Python edition)

Each notebook runs the code of one section of the Tutorials, split into small steps with a bold heading each.
Sections with several scripts (D2: step 8 and nine LHS companions; G1: D01-D16) have one part per script.
A block of code whose heading comment ends with `[BIFKIT]` uses BIFKIT functions. The notebooks write the same figures and files as the
scripts, but into their own folder `Jupyter_Notebooks/outputs/data|figures|logs/<group>/<example>/` (the four
notebooks without a script write to the group `notebooks`), so the files of the scripts in `python/data|figures|logs`
are never replaced. The last cell of a notebook shows the figures it has written.

| notebook | tutorial | script |
|---|---|---|
| `01_A1_install_and_first_run.ipynb` | Tutorials, Part A1 | code of the tutorial |
| `02_A2_four_ways_to_give_a_model.ipynb` | Tutorials, Part A2 | code of the tutorial |
| `03_B1_fold_and_hysteresis.ipynb` | Tutorials, Part B1 (step 1, without its last part) | `python/examples/tutorial/step01_fold_switch.py` |
| `04_B2_pitchfork_and_branch_switching.ipynb` | Tutorials, Part B2 (step 2) | `python/examples/tutorial/step02_pitchfork.py` |
| `05_B3_conservation_laws_and_totals.ipynb` | Tutorials, Part B3 (step 4) | `python/examples/tutorial/step04_conservation_totals.py` |
| `06_B4_symmetry.ipynb` | Tutorials, Part B4 (step 5) | `python/examples/tutorial/step05_symmetry.py` |
| `07_B5_mushroom_and_isola_HSP90.ipynb` | Tutorials, Part B5 (step 6) | `python/examples/tutorial/step06_xpp_import.py` |
| `08_C1_hopf_and_limit_cycles.ipynb` | Tutorials, Part C1 (step 3) | `python/examples/tutorial/step03_hopf_cycles.py` |
| `09_C2_how_a_cycle_branch_ends.ipynb` | Tutorials, Part C2 (step 7) | `python/examples/tutorial/step07_sniper_homoclinic.py` |
| `10_C3_checking_cycles_by_simulation.ipynb` | Tutorials, Part C3 | code of the tutorial |
| `11_D1_two_parameter_scan.ipynb` | Tutorials, Part D1 (step 1, last part) | `python/examples/tutorial/step01_fold_switch.py` |
| `12_D2_LHS_sampling_and_classification.ipynb` | Tutorials, Part D2 (step 8 and the LHS companions) | `python/examples/tutorial/step08_lhs_classification.py`, then `python/examples/lhs_tutorial/lhs01`...`lhs07`, `lhs09`, `lhs12` (one part each) |
| `13_D3_parallel_runs.ipynb` | Tutorials, Part D3 (step 10) | `python/examples/tutorial/step10_detached_lhs_parallel.py` |
| `14_D4_E2_homotopy_MAPK_detached.ipynb` | Tutorials, Parts D4 and E2 (step 11) | `python/examples/tutorial/step11_mapk_detached_lhs.py` |
| `15_E1_noncanonical_switches_three_methods.ipynb` | Tutorials, Part E1 (step 9) | `python/examples/tutorial/step09_potential_vs_inverse.py` |
| `16_E4_BioModels_Tyson_and_Kholodenko.ipynb` | Tutorials, Part E4 | code of the tutorial |
| `17_F1_AUTO07p.ipynb` | Tutorials, Part F1 (step 12) | `python/examples/tutorial/step12_auto07p.py` |
| `18_G1_detached_examples_D01_D16.ipynb` | Tutorials, Part G1 (examples D01-D16) | `python/examples/detached/d01_isola_normal_form.py` ... `d16_embed_snpf.py` (one part each) |
| `19_G1_5_JCE_LHS_study.ipynb` | Tutorials, Part G1.5 | `python/examples/detached/jce_lhs.py` |
| `20_G2_autophagy_diagrams.ipynb` | Tutorials, Part G2 | `python/examples/autophagy/run_autophagy_diagrams.py` |
| `21_Appendix1_example_gallery.ipynb` | Tutorials, Appendix 1 | `python/examples/gallery/plot_all_diagrams.py` |
| `22_C4_cycles_beyond_the_Hopf_point.ipynb` | Tutorials, Part C4 (step 14) | `python/examples/tutorial/step14_cycles_beyond_hopf.py` |
| `23_G2_autophagy_models_A_to_H.ipynb` | autophagy models A, B, C, D, E, F, H (one part each) | `python/examples/autophagy/run_bifkit_modelA.py` ... `run_bifkit_modelH.py` |
| `24_dual_phosphorylation.ipynb` | dual phosphorylation | `python/examples/dual_phosphorylation/dual_phosphorylation.py` (option `--cycles`), then `appendix1_symbolic.py` |
| `25_p53_isolas_study.ipynb` | p53 isolas | `python/examples/p53_isolas/isola_variety.py`, the three compute scripts, then `fig3_plot.py` ... `fig9_plot.py` (one part each) |
| `26_MAPK_benchmark.ipynb` | MAPK benchmark | `python/benchmarks/mapk/gen_exact.py`, `run_bifkit.py`, `compare.py` |
| `27_D3_step10_full_study_1000_sets.ipynb` | Tutorials, Part D3 (step 10, full study) | `python/examples/tutorial/step10_full1000.py` |
| `28_G2_autophagy_LHS_study.ipynb` | autophagy LHS study (block 10 of `run_all.py`) | `python/examples/autophagy/lhs/run_lhs_model.py` for every model, then `figs_lhs.py` and `build_xlsx.py` |

No notebook: Tutorial E3 and step 13 (MatCont) are MATLAB only. The tests (`python/tests/`) and the two drawings
(`make_pipeline_figure.py`, `netH.py`) are run as scripts.
