"""Constants and helpers from canonical code/benchmark/bm_common.py (benchmark-v2.0), bodies unchanged."""
import re, zlib
import numpy as np

SEED = 20261122
SPOT_DIAM_UM = 55.0          # Visium spot diameter; registration QC threshold = 2 diameters (plan sec 6)
REG_QC_UM = 2 * SPOT_DIAM_UM
MIN_SPOTS = 200              # plan sec 6
MIN_SIGNAL_FRAC = 0.10       # plan sec 6
N_SURR = 1000                # plan sec 4.1
N_RANDOM_SETS = 100          # plan sec 3
N_BOOT = 2000

def stable_seed(*parts):
    return [SEED, zlib.crc32("\x1f".join(map(str, parts)).encode())]

def rng(*parts):
    return np.random.default_rng(stable_seed(*parts))

def split_ids(s):
    """'a|b' / list / nan -> sorted unique list of non-empty tokens."""
    if s is None or (isinstance(s, float) and np.isnan(s)):
        return []
    if isinstance(s, (list, tuple, np.ndarray, set)):
        toks = [str(t) for t in s]
    else:
        toks = re.split(r"[|;,]", str(s))
    return sorted({t.strip() for t in toks if t.strip() and t.strip().lower() not in ("nan", "none")})

def join_ids(ids):
    return "|".join(sorted(set(ids)))

def spatial_blocks(xy, side_um=500.0, n_folds=5, seed_parts=("blocks",)):
    """Square blocks of side 500 um anchored at the section minimum; blocks assigned to n_folds at random."""
    xy = np.asarray(xy, float)
    b = np.floor((xy - xy.min(0)) / side_um).astype(int)
    key = b[:, 0] * 100000 + b[:, 1]
    ub = np.unique(key)
    perm = rng(*seed_parts).permutation(len(ub))
    fold_of = {k: perm[i] % n_folds for i, k in enumerate(ub)}
    return np.array([fold_of[k] for k in key])
