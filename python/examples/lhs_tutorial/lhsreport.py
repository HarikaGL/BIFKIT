"""Report figure for an LHS study, shared by the lhs0*.py examples and step 8.

The figure is drawn by bifkit.lhs_report, the Python counterpart of MATLAB's
bk_lhs_report (the same four panels: classes, codimension-1 types found, samples by class, limit-cycle
amplitude). This file keeps the old call report(out, pair, path, title) working.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import bifkit as bk  # noqa: E402


def report(out, pair=(0, 1), path=None, title=None):
    """Draw the LHS report with bifkit.lhs_report. pair = indices of the two sampled parameters (from 0)."""
    # figures of the study [BIFKIT]
    fig = bk.lhs_report(out, pair=pair, path=path, title=title)
    if path:
        print("saved %s" % os.path.basename(path))
    plt.close(fig)
    return fig


def events_of(sample, kind):
    """Events of one LHS sample whose type starts with `kind` ('LP', 'HB', 'BP', ...)."""
    return [e for e in sample["events"] if e["type"].startswith(kind)]
