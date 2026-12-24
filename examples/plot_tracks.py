"""Track plots for an arrayab output.

usage: python examples/plot_tracks.py calls.parquet out_prefix [--chr chr1] [--ref hic_IMR_90] [--rt rt]
       [--zoom 140e6 200e6] [--extra other1.parquet:label ...]

calls.parquet: bins with chr, bin, pc1 (oriented) and optional reference columns (Hi-C eigenvector, replication
timing). Writes <out_prefix>.png and .svg.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

INK, A_COL, B_COL, FILL = "#202a25", "#5f4bb6", "#86a5d9", "#c4ebc8"
BIN = 250_000


def _z(v):
    v = np.asarray(v, float)
    return v / np.nanstd(v)


def track(ax, x, y, label, rho=None):
    y = _z(y)
    ax.fill_between(x, 0, y, where=y > 0, color=A_COL, lw=0, step="mid")
    ax.fill_between(x, 0, y, where=y < 0, color=B_COL, lw=0, step="mid")
    ax.axhline(0, color=INK, lw=0.4)
    ax.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=8, color=INK)
    if rho is not None:
        ax.text(1.0, 0.95, f"ρ vs Hi-C = {rho:.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=7, color=INK)
    ax.set_yticks([]); ax.tick_params(colors=INK, labelsize=7)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("calls"); ap.add_argument("out")
    ap.add_argument("--chr", default="chr1"); ap.add_argument("--ref"); ap.add_argument("--rt")
    ap.add_argument("--zoom", nargs=2, type=float); ap.add_argument("--label", default="array PC1")
    ap.add_argument("--extra", nargs="*", default=[])
    a = ap.parse_args()
    d = pd.read_parquet(a.calls)
    a.label = a.label.replace("\\n", "\n")
    rows = [(a.label, d)] + [(e.split(":")[1].replace("\\n", "\n"), pd.read_parquet(e.split(":")[0])) for e in a.extra]
    c = d[d.chr == a.chr].set_index("bin")
    c = c.reindex(np.arange(c.index.min(), c.index.max() + 1)).rename_axis("bin").reset_index()  # gaps -> NaN
    panels = [(lab, x[x.chr == a.chr].set_index("bin").pc1.reindex(c.bin).values) for lab, x in rows]
    if a.ref:
        panels.append(("Hi-C " + a.ref.replace("hic_", "").replace("IMR_90", "IMR-90").replace("_", " "), c[a.ref].values))
    if a.rt:
        panels.append(("replication timing\n(early up)", -c[a.rt].values))
    ref = c[a.ref].values if a.ref else None
    x = c.bin.values * BIN / 1e6
    fig, axes = plt.subplots(len(panels), 1, figsize=(9, 0.9 * len(panels) + 0.6), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, (lab, y) in zip(axes, panels):
        rho = None
        if ref is not None and not lab.startswith("Hi-C"):
            m = np.isfinite(y) & np.isfinite(ref); rho = spearmanr(y[m], ref[m])[0]
        track(ax, x, y, lab, rho)
    if a.zoom:
        axes[-1].set_xlim(a.zoom[0] / 1e6, a.zoom[1] / 1e6)
    axes[-1].set_xlabel(f"{a.chr} position (Mb)", fontsize=8, color=INK)
    axes[0].set_title(f"A (violet) / B (blue), 250 kb bins; ρ computed over all of {a.chr}", fontsize=9, color=INK, loc="left")
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=150)


if __name__ == "__main__":
    main()
