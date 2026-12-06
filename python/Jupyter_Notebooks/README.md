# How to run the notebooks

1. Install BIFKIT and Jupyter once (from the folder `BIFKIT/python`):

   ```bash
   python -m pip install -e .
   python -m pip install jupyter ipykernel ipympl      # or all at once: python -m pip install -e ".[notebooks]"
   ```

2. Start Jupyter in this folder and open a notebook:

   ```bash
   cd Jupyter_Notebooks
   jupyter notebook          # or: jupyter lab
   ```

3. Run the cells from top to bottom (*Run > Run All Cells*). The first code cell must be run first: it
   puts the `python/` folder (it holds the `bifkit` folder and the examples) on the search path, so the
   notebook uses the toolbox of this package and finds the files of its example.

4. The figures are interactive, as a MATLAB figure window. Each figure appears below its cell with a
   toolbar: **Home** (first view), **Pan** (drag with the left mouse button; drag with the right button to
   zoom), **Zoom** (draw a rectangle) and **Download**. The position of the pointer is shown in the units
   of the axes. This is done by the package `ipympl` (installed in step 1) and switched on by the first
   code cell (`interactive_figures()`). Without `ipympl` the notebooks still run and show the figures as
   pictures; the first cell then says so. The PNG files (500 dpi) are saved in
   `Jupyter_Notebooks/outputs/figures/<group>/<example>/` in both cases, and the last cell lists them.
   Checked in JupyterLab 4 (`jupyter lab`). Notebook 01 runs the installation check as a separate program
   and has no figure cell.

5. To run every notebook without opening them (results go to a new folder `executed/`, the notebooks
   themselves stay unchanged):

   ```bash
   cd Jupyter_Notebooks
   jupyter nbconvert --to notebook --execute --output-dir executed --ExecutePreprocessor.timeout=-1 [0-9]*.ipynb
   ```

Notebooks that use several worker processes (`n_jobs=-1`, `ProcessPoolExecutor`) run as they are on Linux.
On Windows and macOS the worker processes start differently ("spawn"); this was checked on Linux with the
same start method. If a notebook of this kind stops there, run its script from the command line instead
(`python <script>.py`).
Where the results go: everything a notebook computes is saved in `Jupyter_Notebooks/outputs/` (`outputs/data`,
`outputs/figures`, `outputs/logs`, with the same `<group>/<example>/` folders as the scripts). The folders
`python/data`, `python/figures` and `python/logs` are written only by the scripts run on the command line, so a
notebook never replaces their files. (The comments inside the code cells are those of the scripts and name the
folders of the scripts.) To choose another folder, set the environment variable `BIFKIT_OUT` before starting Jupyter.

The notebooks 23 to 28 are the larger examples (autophagy models, dual phosphorylation, the p53 study, the MAPK
benchmark, the full study of step 10 and the autophagy LHS study). The notebooks 26, 27 and 28 use several worker
processes; their second code cell sets the number (`N_JOBS`).

`INDEX.md` lists every notebook with its tutorial and script.
