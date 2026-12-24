"""Bin a bigWig (e.g. replication timing or Hi-C PC1) onto the calling bins. Needs the ``bigwig`` extra."""
from __future__ import annotations

import numpy as np
import pandas as pd


def bin_bigwig(path: str, bins: pd.DataFrame, bin_size: int = 250_000) -> np.ndarray:
    import pyBigWig

    bw = pyBigWig.open(str(path))
    L = bw.chroms()
    out = np.full(len(bins), np.nan)
    for i, (c, b) in enumerate(zip(bins.chr, bins.bin)):
        s = int(b * bin_size)
        if c not in L or s >= L[c]:
            continue
        v = bw.values(c, s, int(min(s + bin_size, L[c])), numpy=True)
        if np.isfinite(v).any():
            out[i] = np.nanmean(v)
    bw.close()
    return out
