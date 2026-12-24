"""arrayab call --beta B.npy --samples S.tsv --probes P.tsv --out out.parquet [--track rt.bw --a-is-high]

beta: .npy float (probes x samples), rows in the order of the probe table's `probe` column *before* filtering
(`--beta-probes` gives that order as a one-per-line file). samples: TSV with a `series` column (optional).
probes: TSV with probe, chr, pos, rel, snp (hg38 if your track is hg38; see scripts/probes_hg38.R)."""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from .core import assign_bins, call_compartments, filter_probes, orient_by_track


def main(argv=None):
    ap = argparse.ArgumentParser(prog="arrayab")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("call")
    c.add_argument("--beta", required=True)
    c.add_argument("--beta-probes", required=True, help="probe IDs, one per line, = rows of --beta")
    c.add_argument("--probes", required=True)
    c.add_argument("--samples")
    c.add_argument("--bin-size", type=int, default=250_000)
    c.add_argument("--min-probes", type=int, default=3)
    c.add_argument("--n-pc", type=int, default=3)
    c.add_argument("--track", help="bigWig for per-chromosome orientation (default assumes replication timing, "
                                   "high = late; pass --a-is-high for tracks where high = A)")
    c.add_argument("--a-is-high", action="store_true")
    c.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    X = np.load(a.beta, mmap_mode="r")
    ids = pd.read_csv(a.beta_probes, header=None)[0].tolist()
    ann = pd.read_csv(a.probes, sep="\t")
    p = assign_bins(filter_probes(ann, keep_ids=ids), a.bin_size, a.min_probes)
    row = pd.Series(np.arange(len(ids)), index=ids)
    B = np.asarray(X[row[p.probe].values], np.float32)
    se = pd.read_csv(a.samples, sep="\t")["series"].values if a.samples else None
    bins = call_compartments(B, p, se, a.n_pc)
    if a.track:
        from .tracks import bin_bigwig
        bins = orient_by_track(bins, bin_bigwig(a.track, bins, a.bin_size), a_is_low=not a.a_is_high)
    bins["start"] = bins.bin * a.bin_size
    bins["compartment"] = np.where(bins.pc1 > 0, "A", "B")
    bins.to_parquet(a.out)
    print(f"{len(p)} probes, {len(bins)} bins -> {a.out}")


if __name__ == "__main__":
    main()
