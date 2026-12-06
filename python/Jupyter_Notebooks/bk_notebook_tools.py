"""Small helpers used by the notebooks in this folder (not part of BIFKIT itself).

script_path(rel)        full path of a file of BIFKIT/python, for example "tutorial/step01_fold_switch.py"
check_setup()           prints the Python and library versions
interactive_figures()   figures with zoom and pan in the notebook (needs the package ipympl)
show_figures(folder, since)   lists the PNG files written in `folder` after time `since` (and shows them
                        when the figures of the notebook are not interactive)
Importing this file sets the folder of the results of the notebooks: Jupyter_Notebooks/outputs/
run_script(rel, *args)  runs a BIFKIT script as on the command line and shows its output
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys
import time
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent          # BIFKIT/python/Jupyter_Notebooks
PY = HERE.parent                                 # BIFKIT/python
OUT = HERE / "outputs"                           # the notebooks save here: outputs/data, outputs/figures, outputs/logs

# Everything a notebook computes is saved in the folder Jupyter_Notebooks/outputs/ and not in python/data,
# python/figures and python/logs, so that a notebook never replaces the files of a script run on the command
# line. BIFKIT reads the folder from the environment variable BIFKIT_OUT; a value set by the user is kept.
os.environ.setdefault("BIFKIT_OUT", str(OUT))


def script_path(rel):
    return str(PY / rel)


def check_setup():
    libs = []
    for lib in ("numpy", "scipy", "sympy", "matplotlib"):
        try:
            libs.append(f"{lib} {__import__(lib).__version__}")
        except ImportError:
            libs.append(f"{lib} NOT INSTALLED")
    print(f"Python {sys.version.split()[0]}  |  " + "  |  ".join(libs))
    if not (PY / "bifkit" / "bifkit.py").exists():
        print("bifkit/bifkit.py NOT FOUND in", PY)


INTERACTIVE = False      # set by interactive_figures()


def interactive_figures():
    """Figures that can be zoomed and moved with the mouse, as a MATLAB figure window.

    Every figure made in the notebook appears below its cell with a toolbar: Home (first view), Pan (drag
    with the left button, zoom with the right button), Zoom (draw a rectangle) and Download. The pointer
    position is shown in data units. The figures stay open, so an earlier figure can still be zoomed after
    later cells have run. The PNG files of the example are saved as when the script is run on the
    command line (500 dpi), in Jupyter_Notebooks/outputs/figures/<group>/<example>/.

    This needs the package ipympl (python -m pip install ipympl; it is part of the "notebooks" option of
    the installation). Without it, or with BIFKIT_NB_STATIC=1 in the environment, the figures are shown
    as pictures. Returns True when the figures are interactive."""
    global INTERACTIVE
    import matplotlib
    import matplotlib.pyplot as plt
    try:
        if os.environ.get("BIFKIT_NB_STATIC", "") == "1":
            raise ImportError("BIFKIT_NB_STATIC=1")
        import ipympl  # noqa: F401
        from IPython import get_ipython
        get_ipython().run_line_magic("matplotlib", "widget")
    except Exception as err:
        INTERACTIVE = False
        print(f"figures: pictures, no zoom ({err}); for zoom and pan: python -m pip install ipympl, then restart the kernel")
        return False
    if not INTERACTIVE:
        # The scripts are written for the command line: they choose the backend that only writes files
        # and close each figure after saving it. In the notebook both calls are skipped, so that the
        # figures stay on the screen and can be zoomed.
        matplotlib.use = lambda *a, **k: None
        plt.switch_backend = lambda *a, **k: None
        plt.close = lambda *a, **k: None
    matplotlib.rcParams["figure.max_open_warning"] = 0      # many figures stay open on purpose
    INTERACTIVE = True
    print("figures: interactive (toolbar next to each figure: Home, Pan, Zoom, Download)")
    return True


def show_figures(folder=None, since=0.0, width=800):
    """List the .png files in `folder` (and its subfolders) written after `since`. They are also shown
    as pictures when the figures of the notebook are not interactive. Without `folder` the whole
    figures folder of the notebooks is searched (Jupyter_Notebooks/outputs/figures/)."""
    from IPython.display import Image, Markdown, display
    if folder is None:
        import bifkit
        folder = os.path.join(bifkit.bifkit_root(), "figures")
    files = sorted((p for p in Path(folder).rglob("*.png") if p.stat().st_mtime >= since - 1),
                   key=lambda p: p.stat().st_mtime)
    if not files:
        print("no new figure in", folder)
    elif INTERACTIVE:
        print("saved figures (500 dpi) in", folder)
    for p in files:
        if INTERACTIVE:
            print("   ", p.relative_to(folder))
        else:
            display(Markdown(f"**{p.relative_to(folder)}**"))
            display(Image(filename=str(p), width=width))


def run_script(rel, *args):
    """Run BIFKIT/python/<rel> with this notebook's Python, from the script's folder. Returns the exit code."""
    script = PY / rel
    env = dict(os.environ, PYTHONUNBUFFERED="1", MPLBACKEND="Agg")
    t0 = time.time()
    p = subprocess.Popen([sys.executable, "-u", script.name, *map(str, args)], cwd=script.parent, env=env,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
    for line in p.stdout:
        print(line, end="")
    p.wait()
    print(f"\nexit code {p.returncode}  |  {time.time() - t0:.0f} s")
    return p.returncode
