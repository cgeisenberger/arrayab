"""Core calling.

Recipe (Fortin & Hansen 2015, minfi ``compartments``), with the changes that made it work on multi-series data:
  1. open-sea, non-SNP probes, binned (default 250 kb), bins with >= ``min_probes`` probes;
  2. M-values, **centred per series** ignoring NaN (removes study offsets that otherwise dominate PC1),
     then NaN -> 0;
  3. probe vectors standardised; mean probe-probe correlation per bin pair computed as (H Z)(H Z)^T, without the
     probe x probe matrix;
  4. row-centre, SVD, first ``n_pc`` components, 2-pass mean smoother that does not cross gaps;
  5. **orientation per chromosome by an external track** (e.g. replication timing: A = early). minfi's
     column-sum rule and mean-beta rules flip chromosomes.
Nothing here forces a 50/50 A/B split; components are median-centred for display only.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


@dataclass
class ProbeFilter:
    relation: tuple[str, ...] = ("OpenSea",)
    drop_snp: bool = True
    autosomes_only: bool = True
    exclude: frozenset[str] = frozenset()


def filter_probes(ann: pd.DataFrame, keep_ids=None, f: ProbeFilter = ProbeFilter()) -> pd.DataFrame:
    """ann columns: probe, chr, pos, rel (Relation_to_Island), snp (bool). Optional chr_orig to require same chrom
    after liftover. ``keep_ids``: probes present on your platform(s)."""
    m = ann.rel.isin(f.relation) & ann.chr.notna() & ann.pos.notna()
    if f.drop_snp and "snp" in ann:
        m &= ~ann.snp.astype(bool)
    if f.autosomes_only:
        m &= ann.chr.isin([f"chr{i}" for i in range(1, 23)])
    if "chr_orig" in ann:
        m &= ann.chr_orig == ann.chr
    if "lift_ok" in ann:
        m &= ann.lift_ok.astype(bool)
    if keep_ids is not None:
        m &= ann.probe.isin(set(keep_ids))
    if f.exclude:
        m &= ~ann.probe.isin(f.exclude)
    out = ann[m].copy()
    out["pos"] = out.pos.astype(np.int64)
    return out


def assign_bins(probes: pd.DataFrame, bin_size: int = 250_000, min_probes: int = 3) -> pd.DataFrame:
    p = probes.copy()
    p["bin"] = (p.pos // bin_size).astype(int)
    n = p.groupby(["chr", "bin"]).probe.transform("size")
    return p[n >= min_probes].sort_values(["chr", "pos"]).reset_index(drop=True)


def smooth_within_runs(x: np.ndarray, bins: np.ndarray, k: int = 3, passes: int = 2) -> np.ndarray:
    """Mean smoother (window k) that does not cross gaps of more than one empty bin."""
    y = np.asarray(x, float).copy()
    runs = np.split(np.arange(len(y)), np.where(np.diff(bins) > 2)[0] + 1)
    for _ in range(passes):
        z = y.copy()
        for r in runs:
            if len(r) >= k:
                z[r] = np.convolve(np.pad(y[r], k // 2, mode="edge"), np.ones(k) / k, "valid")
        y = z
    return y


def m_values(beta: np.ndarray, eps: float = 1e-3) -> np.ndarray:
    b = np.clip(beta, eps, 1 - eps)
    return np.log2(b / (1 - b))


def call_compartments(beta: np.ndarray, probes: pd.DataFrame, series=None, n_pc: int = 3,
                      smooth_k: int = 3) -> pd.DataFrame:
    """beta: probes x samples (rows aligned to ``probes`` from :func:`assign_bins`, NaN allowed).
    series: per-sample batch/series labels for centring (None = one series).
    Returns bins with n_probes and pc1..pc{n_pc} (unoriented: run :func:`orient_by_track` next)."""
    if beta.shape[0] != len(probes):
        raise ValueError("beta rows must align with probes")
    M = _centred_m(beta, series)
    rows = []
    for ch, idx in probes.groupby("chr", sort=False).groups.items():
        idx = np.asarray(idx)
        b = probes.bin.values[idx]
        ub, inv = np.unique(b, return_inverse=True)
        if len(ub) <= n_pc:
            continue
        Z = M[idx] - M[idx].mean(1, keepdims=True)
        Z /= np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12
        H = np.zeros((len(ub), len(idx)), np.float32)
        H[inv, np.arange(len(idx))] = 1
        H /= H.sum(1, keepdims=True)
        HZ = H @ Z
        C = HZ @ HZ.T
        C -= C.mean(1, keepdims=True)
        U = np.linalg.svd(C)[0][:, :n_pc]
        df = pd.DataFrame({"chr": ch, "bin": ub, "n_probes": np.bincount(inv)})
        for k in range(n_pc):
            u = smooth_within_runs(U[:, k], ub, smooth_k)
            df[f"pc{k + 1}"] = u - np.median(u)
        rows.append(df)
    return pd.concat(rows, ignore_index=True)


def _centred_m(beta, series):
    M = m_values(np.asarray(beta, np.float32))
    series = np.zeros(M.shape[1]) if series is None else np.asarray(series)
    for u in np.unique(series):
        c = series == u
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN probe within a series -> NaN -> 0 below
            M[:, c] -= np.nanmean(M[:, c], 1, keepdims=True)
    return np.nan_to_num(M, nan=0.0)


def sample_scores(beta: np.ndarray, probes: pd.DataFrame, bins: pd.DataFrame, series=None, col: str = "pc1"):
    """Per-sample projection of bin-mean M (series-centred) onto an *oriented* component. Caution: in tumours this
    tracks purity x PMD erosion and arm-level copy number more than compartment biology."""
    M = _centred_m(beta, series)
    key = pd.MultiIndex.from_arrays([probes.chr, probes.bin])
    w = bins.set_index(["chr", "bin"])[col].reindex(key).values
    ok = np.isfinite(w)
    df = pd.DataFrame(M[ok]).groupby([probes.chr.values[ok], probes.bin.values[ok]]).mean()
    wb = bins.set_index(["chr", "bin"])[col].reindex(df.index).values
    B = df.values - df.values.mean(1, keepdims=True)
    return B.T @ wb


def orient_by_track(bins: pd.DataFrame, track: pd.Series, cols=("pc1", "pc2", "pc3"),
                    a_is_low: bool = True, min_bins: int = 10) -> pd.DataFrame:
    """Flip each component per chromosome so it correlates with A = ``track`` low (a_is_low=True, e.g. replication
    timing where high = late) or A = track high. ``track`` aligned to ``bins`` rows. Adds sign_source column."""
    out = bins.copy()
    t = np.asarray(track, float)
    for c in cols:
        if c not in out:
            continue
        for ch, g in out.groupby("chr").groups.items():
            g = np.asarray(g)
            v, r = out[c].values[g], t[g]
            m = np.isfinite(v) & np.isfinite(r)
            rho = spearmanr(v[m], r[m])[0] if m.sum() >= min_bins else np.nan
            if np.isfinite(rho) and ((rho > 0) == a_is_low):
                out.loc[g, c] = -v
    out["sign_source"] = "external_track_per_chromosome"
    return out


def choose_pc_by_density(bins: pd.DataFrame, cols=("pc1", "pc2", "pc3")) -> pd.Series:
    """Hi-C-independent hint for which component is the compartment axis: |Spearman| with probe density per bin.
    Exploratory: picked the Hi-C-best component in 14/19 tumour groups, failed badly once. Inspect, don't trust."""
    return pd.Series({c: abs(spearmanr(bins[c], bins.n_probes)[0]) for c in cols if c in bins})
