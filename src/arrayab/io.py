"""Reading beta matrices, sample sheets and the bundled reference data."""
from __future__ import annotations

import re
from importlib.resources import files
from pathlib import Path

import numpy as np
import pandas as pd

_V2_SUFFIX = re.compile(r"_[A-Z]{2}\d+$")


def read_beta(path: str | Path, probe_ids: str | Path | None = None) -> pd.DataFrame:
    """Probes x samples beta matrix as a DataFrame (index = probe IDs, columns = sample names).

    Accepts
      * .csv / .tsv / .txt (optionally .gz): first column = probe IDs, header = sample names
        (e.g. ``write.csv(getBeta(x), "beta.csv")`` in R, or a GEO series-matrix body);
      * .parquet: probe IDs in the index or in a column named ``probe`` / ``ID_REF``;
      * .npy: needs ``probe_ids`` (one ID per line = rows); samples are named s0, s1, ...
    Values > 1 are assumed to be percentages and divided by 100.
    """
    p = Path(path)
    name = p.name.lower()
    if name.endswith(".npy"):
        if probe_ids is None:
            raise ValueError(".npy input needs probe_ids (one ID per line)")
        X = np.load(p, mmap_mode="r")
        ids = pd.read_csv(probe_ids, header=None)[0].astype(str).tolist()
        df = pd.DataFrame(np.asarray(X, np.float32), index=ids, columns=[f"s{i}" for i in range(X.shape[1])])
    elif name.endswith(".parquet"):
        df = pd.read_parquet(p)
        for c in ("probe", "ID_REF", "TargetID"):
            if c in df.columns:
                df = df.set_index(c)
                break
    elif re.search(r"\.(csv|tsv|txt)(\.gz)?$", name):
        sep = "," if ".csv" in name else "\t"
        df = pd.read_csv(p, sep=sep, index_col=0, comment="!")
    else:
        raise ValueError(f"unsupported beta file: {p}")
    df.index = df.index.astype(str)
    df = df.apply(pd.to_numeric, errors="coerce").astype(np.float32)
    if np.nanmax(df.values) > 1.5:
        df /= 100.0
    return collapse_epicv2_ids(df)


def collapse_epicv2_ids(df: pd.DataFrame) -> pd.DataFrame:
    """EPIC v2 IDs carry a replicate suffix (cg00000029_TC21). Strip it and average replicate probes so v2 data
    matches the CpG-keyed probe table."""
    if not df.index.str.contains(_V2_SUFFIX).any():
        return df
    key = df.index.str.replace(_V2_SUFFIX, "", regex=True)
    return df.groupby(key).mean()


def read_samples(path: str | Path | None, samples: list[str]) -> np.ndarray | None:
    """Series label per beta column. Sheet: TSV/CSV with a ``series`` column and, ideally, a ``sample`` column
    matching the beta column names (otherwise rows must be in column order)."""
    if path is None:
        return None
    s = pd.read_csv(path, sep=None, engine="python")
    if "series" not in s.columns:
        raise ValueError("sample sheet needs a 'series' column")
    if "sample" in s.columns:
        m = s.set_index(s["sample"].astype(str))["series"].reindex(samples)
        if m.isna().any():
            raise ValueError(f"{int(m.isna().sum())} beta columns missing from the sample sheet")
        return m.values
    if len(s) != len(samples):
        raise ValueError("sample sheet has no 'sample' column and a different number of rows than beta columns")
    return s["series"].values


def load_probes(path: str | Path | None = None) -> pd.DataFrame:
    """Probe table: probe, chr, pos, rel, snp (+ same_chr, platforms). Default = bundled open-sea table (hg38;
    450k, EPIC v1 and EPIC v2, built by scripts/probes_hg38.R from the Bioconductor annotation packages)."""
    src = path or files("arrayab") / "data" / "opensea_probes_hg38.tsv.gz"
    with (open(src, "rb") if path else src.open("rb")) as fh:
        t = pd.read_csv(fh, sep="\t", compression="gzip" if str(src).endswith(".gz") else None)
    if "same_chr" in t.columns:
        t = t.rename(columns={"same_chr": "lift_ok"})
    return t


def load_rt(bins: pd.DataFrame, bin_size: int = 250_000) -> np.ndarray:
    """Bundled replication timing (4DN 2-stage Repli-seq, hg38; log2 early/late, mean of 3 cell types; high =
    early) averaged onto ``bins`` (bin_size must be a multiple of 50 kb)."""
    if bin_size % 50_000:
        raise ValueError("bundled replication timing needs bin_size as a multiple of 50 kb")
    with (files("arrayab") / "data" / "rt_hg38_50kb.tsv.gz").open("rb") as fh:
        rt = pd.read_csv(fh, sep="\t", compression="gzip")
    rt["bin"] = rt.start // bin_size
    m = rt.groupby(["chr", "bin"]).rt_early.mean()
    return m.reindex(pd.MultiIndex.from_arrays([bins.chr, bins.bin])).values
