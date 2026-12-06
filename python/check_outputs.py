"""Check that the runs produced every expected output file.

The package ships no figures and no results: every file in python/data, python/figures and python/logs is
made by running the scripts (python run_all.py). Afterwards, from any folder:

    python check_outputs.py              every block
    python check_outputs.py tutorial     only the files of one group (the first folder below data/figures/logs)

expected_outputs.txt (next to this file) lists the files of a complete run, one path per line, relative to
the python/ folder. For each group this script prints how many of them were found and names the missing and
the empty ones. A console log whose name ends in _incomplete.txt belongs to a run that stopped with an error;
these are listed too. Exit status 0 when nothing is missing.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main(groups):
    listfile = os.path.join(HERE, "expected_outputs.txt")
    if not os.path.isfile(listfile):
        print("expected_outputs.txt not found next to check_outputs.py")
        return 2
    with open(listfile) as f:
        expected = [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]
    by_group = {}
    for rel in expected:
        parts = rel.split("/")
        group = parts[1] if len(parts) > 2 else "(top)"       # data|figures|logs / <group> / ...
        by_group.setdefault(group, []).append(rel)
    bad = 0
    for group in sorted(by_group):
        if groups and group not in groups:
            continue
        missing = [r for r in by_group[group] if not os.path.isfile(os.path.join(HERE, *r.split("/")))]
        empty = [r for r in by_group[group] if r not in missing and os.path.getsize(os.path.join(HERE, *r.split("/"))) == 0]
        n = len(by_group[group])
        print("%-22s %4d of %4d files found" % (group, n - len(missing), n))
        for r in missing:
            print("    missing: " + r)
        for r in empty:
            print("    empty:   " + r)
        bad += len(missing) + len(empty)
    stopped = []
    for top, _, files in os.walk(os.path.join(HERE, "logs")):
        stopped += [os.path.relpath(os.path.join(top, f), HERE).replace(os.sep, "/") for f in files if f.endswith("_incomplete.txt")]
    for r in sorted(stopped):
        print("run stopped with an error: " + r)
    print("all expected files are there" if bad == 0 and not stopped else "%d file(s) missing or empty, %d run(s) stopped" % (bad, len(stopped)))
    return 0 if bad == 0 and not stopped else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
