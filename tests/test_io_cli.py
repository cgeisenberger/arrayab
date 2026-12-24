import numpy as np
import pandas as pd
import pytest

from arrayab import load_probes, load_rt, read_beta, read_samples
from arrayab.cli import main
from test_core import synth


def test_bundled_data():
    p = load_probes()
    assert {"probe", "chr", "pos", "rel", "snp", "lift_ok", "platforms"} <= set(p.columns)
    assert len(p) > 600_000 and (p.rel == "OpenSea").all()
    bins = pd.DataFrame({"chr": ["chr1", "chr1"], "bin": [10, 400]})
    rt = load_rt(bins)
    assert np.isfinite(rt).all()
    with pytest.raises(ValueError):
        load_rt(bins, 120_000)


def test_read_formats(tmp_path):
    df = pd.DataFrame({"a": [0.1, 0.9], "b": [0.2, np.nan]}, index=["cg1", "cg2"])
    df.to_csv(tmp_path / "b.csv")
    df.rename_axis("ID_REF").to_csv(tmp_path / "b.tsv.gz", sep="\t")
    df.rename_axis("probe").reset_index().to_parquet(tmp_path / "b.parquet")
    np.save(tmp_path / "b.npy", df.values); (tmp_path / "ids.txt").write_text("cg1\ncg2\n")
    for f in ("b.csv", "b.tsv.gz", "b.parquet"):
        r = read_beta(tmp_path / f)
        assert list(r.index) == ["cg1", "cg2"] and r.shape == (2, 2)
    assert read_beta(tmp_path / "b.npy", tmp_path / "ids.txt").shape == (2, 2)
    (df * 100).to_csv(tmp_path / "pct.csv")
    assert read_beta(tmp_path / "pct.csv").max().max() <= 1


def test_epicv2_suffix_collapse(tmp_path):
    df = pd.DataFrame({"a": [0.2, 0.4, 0.9]}, index=["cg1_TC21", "cg1_BC11", "cg2_TC11"])
    df.to_csv(tmp_path / "v2.csv")
    r = read_beta(tmp_path / "v2.csv")
    assert sorted(r.index) == ["cg1", "cg2"] and abs(r.loc["cg1", "a"] - 0.3) < 1e-6


def test_samples_sheet(tmp_path):
    pd.DataFrame({"sample": ["b", "a"], "series": ["S2", "S1"]}).to_csv(tmp_path / "s.tsv", sep="\t", index=False)
    assert list(read_samples(tmp_path / "s.tsv", ["a", "b"])) == ["S1", "S2"]


def test_cli_end_to_end(tmp_path):
    ann, beta, se, truth = synth()
    ann.to_csv(tmp_path / "probes.tsv", sep="\t", index=False)
    cols = [f"x{i}" for i in range(beta.shape[1])]
    pd.DataFrame(beta, index=ann.probe, columns=cols).to_csv(tmp_path / "beta.csv.gz")
    pd.DataFrame({"sample": cols, "series": se}).to_csv(tmp_path / "s.tsv", sep="\t", index=False)
    main(["call", "--beta", str(tmp_path / "beta.csv.gz"), "--probes", str(tmp_path / "probes.tsv"),
          "--samples", str(tmp_path / "s.tsv"), "--no-orient", "--out", str(tmp_path / "ab.tsv")])
    out = pd.read_csv(tmp_path / "ab.tsv", sep="\t")
    assert {"chr", "start", "end", "compartment", "pc1", "pc2", "pc3", "n_probes"} <= set(out.columns)
    tr = np.array([truth[(c, b)] for c, b in zip(out.chr, out.bin)])
    assert abs(np.corrcoef(out.pc1, tr)[0, 1]) > 0.7
