# arrayab

A/B compartment calling from Illumina methylation arrays (450k / EPIC). It re-implements the Fortin & Hansen (2015)
approach (minfi `compartments()`) in numpy, with fixes that make it work on data pooled from many studies.

## What differs from minfi

| Issue in practice | Fix here |
|---|---|
| Study/series offsets dominate PC1 when pooling GEO series (ρ vs Hi-C ≈ 0.2) | M-values centred **per series**, ignoring NaN, then NaN → 0 (ρ ≈ 0.5–0.6) |
| `extractAB` after `compartments()` errors (already applied internally) | single call path |
| Sign rules (column sums / mean β) flip whole chromosomes | sign set **per chromosome by an external track**, e.g. replication timing (A = early) |
| Median-centred eigenvector forces a 50/50 A/B split | components kept continuous; `A`/`B` label is display only |
| hg19, 450k/EPIC annotation per package | one bundled hg38 open-sea table for 450k, EPIC v1 and EPIC v2 (`scripts/probes_hg38.R`) |
| orientation needs your own track | bundled 4DN replication timing (hg38); `--track` to override |
| probe × probe correlation matrix per chromosome (memory) | bin × bin via (H Z)(H Z)ᵀ |
| smoothing across gaps | smoother stops at gaps of more than one empty bin |

## Example tracks

These are GEO tumour arrays (about 1,000 per group), called with the defaults and oriented by replication timing. They
are compared with the 4DN Hi-C eigenvector of IMR-90 fibroblasts and with replication timing (both hg38, 250 kb).

![chr1](docs/track_chr1.png)

Zoom on chr2, 30–90 Mb:

![chr2 zoom](docs/track_chr2_zoom.png)

The array tracks reproduce the large A/B blocks seen in Hi-C. Replication timing matches Hi-C more closely
(ρ ≈ 0.8 on these chromosomes). Different tumour types give nearly the same track: the calls show constitutive
compartments, not tissue-specific ones. Plots are made with `arrayab plot` (see HOWTO).

## Quick start

```bash
uv sync --extra all
uv run arrayab call --beta beta.csv.gz --samples samples.tsv --out ab.parquet   # probes + orientation bundled
uv run arrayab plot ab.parquet:"my cohort" --chr chr1 --rt --out chr1
```

- **Input:** a probes × samples beta matrix (CSV/TSV/parquet/npy, or a GEO series matrix) and a sample sheet (`sample`, `series`). Works for 450k, EPIC v1 and EPIC v2.
- **Output:** one row per 250 kb bin (hg38), with `compartment`, oriented `pc1..pc3` (positive = A) and probe counts.
- **Walkthrough:** **[HOWTO.md](HOWTO.md)** covers inputs from minfi, SeSAMe and GEO, options, checking against Hi-C, plotting, the Python API and the bundled data.

## Defaults and caveats

These come from exploratory work on about 19 tumour groups of GEO arrays. They are not validated thresholds.

- **Defaults:** open-sea, non-SNP probes (MAF ≥ 0.01 removed); 250 kb bins; ≥ 3 probes per bin; 3 components.
- **Wrong component in some cohorts:** check `pc2` and `pc3` too. `choose_pc_by_density` is only a hint (it failed on one of 19 groups).
- **Validation:** use `block_bootstrap_spearman` against a Hi-C eigenvector; naive CIs are too narrow.
- **What the calls recover:** constitutive A/B structure, at best ρ ≈ 0.6 vs Hi-C. Replication timing alone usually does better, and calls are not tissue-specific.
- **Per-sample scores** mostly track tumour purity, PMD erosion and arm-level copy number, not compartment biology.
- **TAD boundaries** cannot be resolved at array probe density.

## Licence

Artistic License 2.0 (`LICENSE`), the same licence as minfi. This is an independent numpy re-implementation of the method in
Fortin & Hansen (2015), *Genome Biology* 16:180; please cite that paper. Bundled annotation is derived from Bioconductor Illumina annotation packages; replication timing is from the 4D Nucleome portal (see HOWTO §8).
