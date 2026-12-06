"""Folders of the autophagy Latin-hypercube study (no path to edit, no cd needed).
Every script of this folder writes into the folders of its model, whatever the current directory is:
    python/data/autophagy/lhs_<KEY>/      lhs_<KEY>_*.pkl, an_<KEY>.pkl, infl_<KEY>.json, gal_<KEY>.json, lhs_<KEY>_samples.csv, lhs_<KEY>_features.csv
    python/figures/autophagy/lhs_<KEY>/   lhs_<KEY>_gallery.png, lhs_<KEY>_sample_<INDEX>.png
    python/logs/autophagy/lhs_<KEY>/      lhs_<KEY>_<script>.txt (console output of each script)
and the scripts that combine all models (figs_lhs.py, build_xlsx.py, gen_param_table.py) into .../lhs_all_models/.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                                                       # bkmodels*.py, roles.py, lhs_run.py
sys.path.insert(0, os.environ.get("BIFKIT_PY", os.path.join(HERE, "..", "..", "..")))   # the python/ folder (it holds the bifkit folder)
import bifkit as bk  # noqa: E402


def model(key, step=None):
    """Folders of model KEY; step = name of the calling script: also saves its console output."""
    return bk.example("autophagy", "lhs_" + key, console=step is not None, log=step)


def all_models(step=None):
    """Folders of the results that combine all models."""
    return bk.example("autophagy", "lhs_all_models", console=step is not None, log=step)


def data(key, fname):
    """Path of a data file of model KEY (the folder is created when missing)."""
    return model(key).file("data", fname)
