from __future__ import annotations

import numpy as np
from scipy.stats import spearmanr


def block_bootstrap_spearman(a, b, chrs, block: int = 20, n_boot: int = 1000, seed: int = 0):
    """Spearman rho with a 95% CI from a block bootstrap over ``block`` consecutive bins within chromosome
    (bins are autocorrelated; a naive CI is far too narrow)."""
    a, b, chrs = map(np.asarray, (a, b, chrs))
    m = np.isfinite(a) & np.isfinite(b)
    a, b, chrs = a[m], b[m], chrs[m]
    edges = np.concatenate([[0], np.where(chrs[1:] != chrs[:-1])[0] + 1, [len(a)]])
    ids = [np.arange(i, min(i + block, e)) for s, e in zip(edges[:-1], edges[1:]) for i in range(s, e, block)]
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(n_boot):
        pick = np.concatenate([ids[i] for i in rng.integers(0, len(ids), len(ids))])
        bs.append(spearmanr(a[pick], b[pick])[0])
    return spearmanr(a, b)[0], float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))
