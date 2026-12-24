"""Track plots (needs the ``plot`` extra: matplotlib)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

INK, A_COL, B_COL = "#202a25", "#5f4bb6", "#86a5d9"


def plot_tracks(calls: list[tuple[str, pd.DataFrame]], chrom: str, bin_size: int = 250_000, refs=(),
                rt: str | None = None, zoom=None, out: str | None = None):
    """calls: [(label, bins df with chr/bin/pc1)]; refs: column names in the first df to draw as reference tracks
    (e.g. 'hic_IMR90'); rt: column with replication timing (high = early). Saves out.png and out.svg if given."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d0 = calls[0][1]
    c = d0[d0.chr == chrom].set_index("bin")
    c = c.reindex(np.arange(c.index.min(), c.index.max() + 1)).rename_axis("bin").reset_index()  # gaps -> NaN
    panels = [(lab, d[d.chr == chrom].set_index("bin").pc1.reindex(c.bin).values) for lab, d in calls]
    panels += [(r, c[r].values) for r in refs]
    if rt:
        panels.append(("replication timing\n(early up)", c[rt].values))
    ref = c[refs[0]].values if refs else None
    x = c.bin.values * bin_size / 1e6
    fig, axes = plt.subplots(len(panels), 1, figsize=(9, 0.9 * len(panels) + 0.6), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, (lab, y) in zip(axes, panels):
        y = np.asarray(y, float) / np.nanstd(y)
        ax.fill_between(x, 0, y, where=y > 0, color=A_COL, lw=0, step="mid")
        ax.fill_between(x, 0, y, where=y < 0, color=B_COL, lw=0, step="mid")
        ax.axhline(0, color=INK, lw=0.4)
        ax.set_ylabel(lab, rotation=0, ha="right", va="center", fontsize=8, color=INK)
        if ref is not None and lab != refs[0]:
            m = np.isfinite(y) & np.isfinite(ref)
            ax.text(1.0, 0.95, f"ρ vs {refs[0]} = {spearmanr(y[m], ref[m])[0]:.2f}", transform=ax.transAxes,
                    ha="right", va="top", fontsize=7, color=INK)
        ax.set_yticks([]); ax.tick_params(colors=INK, labelsize=7)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
    if zoom:
        axes[-1].set_xlim(zoom[0] / 1e6, zoom[1] / 1e6)
    axes[-1].set_xlabel(f"{chrom} position (Mb)", fontsize=8, color=INK)
    axes[0].set_title(f"A (violet) / B (blue), {bin_size // 1000} kb bins; ρ over all of {chrom}", fontsize=9,
                      color=INK, loc="left")
    fig.tight_layout()
    if out:
        for ext in ("png", "svg"):
            fig.savefig(f"{out}.{ext}", dpi=150)
    return fig
