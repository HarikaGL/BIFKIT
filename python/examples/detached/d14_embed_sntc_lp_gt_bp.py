"""D14. SNTC (LP > BP) with a constant flux h (modified)
Expected: published: transcritical at s = 0 and a fold at s = -1/4 on the branch through it; with h = -0.01 the branches separate and the upper branch is detached, starting at a fold at s = -0.230371
Figure: python/figures/detached/d14_embed_sntc_lp_gt_bp/d14_embed_sntc_lp_gt_bp.png (published | modified equation)
Model reference: Harika and Sriram, ACS Omega 11:57307 (2026)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D14")
