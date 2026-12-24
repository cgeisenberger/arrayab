import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from arrayab import assign_bins, call_compartments, filter_probes, orient_by_track, block_bootstrap_spearman, sample_scores


def synth(n_bins=120, per_bin=6, n_samp=150, n_series=3, seed=0):
    """Two chromosomes; truth A/B blocks; samples vary in a shared B-bin hypomethylation factor + series offsets."""
    rng = np.random.default_rng(seed)
    rows, truth = [], {}
    for ch in ("chr1", "chr2"):
        ab = np.repeat(rng.choice([-1, 1], n_bins // 10), 10).astype(float)
        for b in range(n_bins):
            truth[(ch, b)] = ab[b]
            for j in range(per_bin):
                rows.append((f"{ch}_{b}_{j}", ch, b * 250_000 + j * 1000 + 1, "OpenSea", False))
    ann = pd.DataFrame(rows, columns=["probe", "chr", "pos", "rel", "snp"])
    f = rng.normal(size=n_samp)                       # per-sample B-compartment loss factor
    se = rng.integers(0, n_series, n_samp)
    off = rng.normal(0, 1.5, (n_series,))
    t = np.array([truth[(c, p // 250_000)] for c, p in zip(ann.chr, ann.pos)])
    M = 1.5 + (t < 0)[:, None] * (0.8 * f)[None, :] + off[se][None, :] + rng.normal(0, 0.6, (len(ann), n_samp))
    beta = 1 / (1 + 2.0 ** -M)
    return ann, beta, se, truth


def test_recovers_truth_and_orientation():
    ann, beta, se, truth = synth()
    p = assign_bins(filter_probes(ann))
    bins = call_compartments(beta, p, se)
    rt = np.array([-truth[(c, b)] for c, b in zip(bins.chr, bins.bin)]) + np.random.default_rng(1).normal(0, .5, len(bins))
    o = orient_by_track(bins, rt, a_is_low=True)
    tr = np.array([truth[(c, b)] for c, b in zip(o.chr, o.bin)])
    assert spearmanr(o.pc1, tr)[0] > 0.7
    r, lo, hi = block_bootstrap_spearman(o.pc1.values, tr, o.chr.values, n_boot=100)
    assert lo < r < hi


def test_series_centring_matters_with_missing():
    ann, beta, se, truth = synth(seed=3)
    beta = beta.copy(); beta[np.random.default_rng(0).random(beta.shape) < 0.05] = np.nan
    p = assign_bins(filter_probes(ann))
    a = call_compartments(beta, p, se); b = call_compartments(beta, p, None)
    tr = np.array([truth[(c, x)] for c, x in zip(a.chr, a.bin)])
    assert abs(spearmanr(a.pc1, tr)[0]) >= abs(spearmanr(b.pc1, tr)[0]) - 0.05


def test_filters_and_scores():
    ann, beta, se, truth = synth()
    ann.loc[0, "snp"] = True; ann.loc[1, "rel"] = "Island"
    p = filter_probes(ann)
    assert ann.probe[0] not in set(p.probe) and ann.probe[1] not in set(p.probe)
    p = assign_bins(p)
    keep = ann.probe.isin(p.probe).values
    bins = call_compartments(beta[keep], p, se)
    s = sample_scores(beta[keep], p, bins, se)
    assert s.shape == (beta.shape[1],) and np.isfinite(s).all()
