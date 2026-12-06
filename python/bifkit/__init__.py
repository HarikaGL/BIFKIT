"""BIFKIT for Python. The toolbox is the file bifkit.py in this folder (as the folder matlab/bifkit holds
the MATLAB toolbox). With the folder python/ on the path,

    import bifkit as bk

gives the module bifkit.py itself, so bk.bifurcation, bk.limit_cycles, ... are used as before.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys
from . import bifkit as _toolbox

_toolbox.__path__ = __path__             # the toolbox module stands for the package: bifkit.bifkit and
_toolbox.bifkit = _toolbox               # `python -m bifkit` keep working
sys.modules[__name__] = _toolbox         # `import bifkit` is the toolbox module
