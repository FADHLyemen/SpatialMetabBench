"""Run scFEA.py (unmodified) with the global numpy/random seed fixed (MAGIC imputation draws from numpy's global RNG).
NB: scFEA.py itself calls torch.manual_seed(16) before building the network; that tool-internal seed is kept as is.
usage: python scfea_seeded.py <seed> <scFEA.py> [scFEA args...]"""
import sys, os, random, runpy, numpy as np
seed = int(sys.argv[1]); script = sys.argv[2]
random.seed(seed); np.random.seed(seed)
try:
    import torch; torch.manual_seed(seed)
except Exception: pass
sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
sys.argv = [script] + sys.argv[3:]
runpy.run_path(script, run_name='__main__')
