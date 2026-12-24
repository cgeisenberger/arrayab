"""Command line: ``arrayab call`` and ``arrayab plot``. See HOWTO.md."""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from .core import assign_bins, call_compartments, choose_pc_by_density, filter_probes, orient_by_track
from .io import load_probes, load_rt, read_beta, read_samples
from .validate import block_bootstrap_spearman


def _call(a):
    beta = read_beta(a.beta, a.beta_probes)
    ann = load_probes(a.probes)
    p = assign_bins(filter_probes(ann, keep_ids=beta.index), a.bin_size, a.min_probes)
    if len(p) == 0:
        raise SystemExit("no probes left after filtering: are the beta row names Illumina probe IDs (cg...)?")
    B = beta.loc[p.probe].values
    se = read_samples(a.samples, list(beta.columns))
    print(f"{beta.shape[1]} samples; {len(p)} open-sea probes in {p.groupby(['chr', 'bin']).ngroups} bins"
          + ("" if se is not None else "  (no --samples: all samples treated as one series)"))
    if beta.shape[1] < 30:
        print("warning: fewer than 30 samples; compartment calls from correlations across samples will be noisy")
    bins = call_compartments(B, p, se, a.n_pc)
    if a.track:
        from .tracks import bin_bigwig
        t, low, src = bin_bigwig(a.track, bins, a.bin_size), not a.a_is_high, a.track
    elif not a.no_orient:
        t, low, src = load_rt(bins, a.bin_size), False, "bundled replication timing (4DN, hg38)"
    else:
        t = None
    if t is not None:
        bins = orient_by_track(bins, t, cols=[f"pc{k + 1}" for k in range(a.n_pc)], a_is_low=low)
        bins["orient_track"] = t
        bins["sign_source"] = src
    for spec in a.ref or []:
        name, path = spec.split("=", 1)
        from .tracks import bin_bigwig
        bins[name] = bin_bigwig(path, bins, a.bin_size)
        if t is not None:  # orient the reference the same way so A is positive
            bins[name] = orient_by_track(bins.assign(_r=bins[name]), t, cols=["_r"], a_is_low=low)["_r"]
        for k in range(a.n_pc):
            r, lo, hi = block_bootstrap_spearman(bins[f"pc{k + 1}"].values, bins[name].values, bins.chr.values,
                                                 n_boot=200)
            print(f"  pc{k + 1} vs {name}: rho {r:.2f} [{lo:.2f}, {hi:.2f}]")
    dens = choose_pc_by_density(bins, [f"pc{k + 1}" for k in range(a.n_pc)])
    print("  |rho| with probe density (hint for the compartment component):",
          ", ".join(f"{k} {v:.2f}" for k, v in dens.items()))
    bins["start"] = bins.bin * a.bin_size
    bins["end"] = bins.start + a.bin_size
    bins["compartment"] = np.where(bins.pc1 > 0, "A", "B")
    lead = ["chr", "start", "end", "bin", "n_probes", "compartment"]
    bins = bins[lead + [c for c in bins.columns if c not in lead]]
    if a.out.endswith((".tsv", ".txt", ".tsv.gz")):
        bins.to_csv(a.out, sep="\t", index=False)
    else:
        bins.to_parquet(a.out)
    print(f"-> {a.out}")


def _plot(a):
    from .plot import plot_tracks
    calls = []
    for spec in a.calls:
        path, _, lab = spec.partition(":")
        d = pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path, sep="\t")
        calls.append(((lab or path).replace("\\n", "\n"), d))
    plot_tracks(calls, a.chr, a.bin_size, refs=a.refs, rt="orient_track" if a.rt else None,
                zoom=a.zoom, out=a.out)
    print(f"-> {a.out}.png / .svg")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="arrayab", description="A/B compartments from methylation arrays")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("call", help="call compartments from a beta matrix")
    c.add_argument("--beta", required=True, help="beta matrix: .csv/.tsv(.gz), .parquet or .npy (probes x samples)")
    c.add_argument("--beta-probes", help="for .npy only: probe IDs, one per line")
    c.add_argument("--samples", help="sample sheet with columns sample, series (strongly recommended)")
    c.add_argument("--probes", help="probe table (default: bundled hg38 open-sea table, 450k/EPIC/EPICv2)")
    c.add_argument("--bin-size", type=int, default=250_000)
    c.add_argument("--min-probes", type=int, default=3)
    c.add_argument("--n-pc", type=int, default=3)
    c.add_argument("--track", help="bigWig for orientation instead of the bundled replication timing")
    c.add_argument("--a-is-high", action="store_true", help="with --track: high values = A (e.g. a Hi-C "
                   "eigenvector oriented to A). Default assumes high = late replication = B")
    c.add_argument("--no-orient", action="store_true", help="skip orientation (signs arbitrary per chromosome)")
    c.add_argument("--ref", action="append", metavar="NAME=PATH.bw",
                   help="reference bigWig (e.g. Hi-C eigenvector) to add as a column and compare against")
    c.add_argument("--out", required=True, help=".parquet (default) or .tsv")
    c.set_defaults(func=_call)
    p = sub.add_parser("plot", help="plot tracks from one or more call outputs")
    p.add_argument("calls", nargs="+", help="call output(s), optionally PATH:LABEL")
    p.add_argument("--chr", default="chr1")
    p.add_argument("--refs", nargs="*", default=[], help="reference columns (from --ref) to draw")
    p.add_argument("--rt", action="store_true", help="also draw the orientation track")
    p.add_argument("--zoom", nargs=2, type=float, metavar=("START", "END"))
    p.add_argument("--bin-size", type=int, default=250_000)
    p.add_argument("--out", required=True, help="output prefix (.png and .svg written)")
    p.set_defaults(func=_plot)
    a = ap.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
