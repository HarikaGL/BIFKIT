"""Command line of BIFKIT:  python -m bifkit model.ode --par name --range lo hi ...  (see bifkit.py, main).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys
from .bifkit import main

sys.exit(main())
