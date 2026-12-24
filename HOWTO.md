# How to call A/B compartments from methylation arrays with arrayab

This guide goes from a set of array samples to an A/B compartment track, a plot and a comparison with Hi-C.

## 0. What you need

- **Many samples of one tissue or tumour type.** Hundreds is good; below about 30 the calls get noisy.
  - The method finds compartments from how open-sea CpGs co-vary *across samples*.
  - A single sample has no compartment signal.
- **Beta values** (0–1, or 0–100) from Illumina 450k, EPIC v1 or EPIC v2.
- **The series or batch of each sample.** This is strongly recommended when you pool studies. Study offsets otherwise dominate the first component (ρ vs Hi-C drops from about 0.5 to about 0.2 in our data).

The probe table (hg38) and the orientation track (replication timing) are bundled, so you don't have to supply them.

## 1. Install

```bash
git clone git@github.com:cgeisenberger/arrayab.git && cd arrayab
uv sync --extra all          # numpy/pandas/scipy + pyBigWig (bigWig tracks) + matplotlib (plots)
uv run pytest -q             # optional: 8 tests, a few seconds
```
Without uv: `pip install ".[all]"`.

## 2. Prepare the inputs

### 2a. Beta matrix, probes × samples

Row names are Illumina probe IDs (`cg…`). Column names are sample names.

| Format | Layout |
|---|---|
| `.csv`, `.tsv`, `.txt` (gzip ok) | first column = probe IDs, header = sample names |
| `.parquet` | probe IDs in the index or in a column `probe` / `ID_REF` |
| `.npy` | numbers only; pass the row IDs with `--beta-probes ids.txt` |

- Missing values are fine.
- Values above 1 are taken as percentages.
- EPIC v2 IDs with replicate suffixes (`cg00000029_TC21`) are collapsed to the CpG by averaging.

From R and minfi:
```r
library(minfi)
rgset <- read.metharray.exp("idats/")              # or read.metharray.sheet()
mset  <- preprocessNoob(rgset)                       # any normalisation you normally use
write.csv(getBeta(mset), gzfile("beta.csv.gz"))
```

From R and SeSAMe:
```r
library(sesame)
betas <- openSesame("idats/")
write.csv(betas, gzfile("beta.csv.gz"))
```

From a GEO series matrix (`GSExxxx_series_matrix.txt.gz`): the table body is already probes × samples, with `ID_REF` as the first column. Lines starting with `!` are skipped, so you can pass the file directly:
```bash
uv run arrayab call --beta GSE12345_series_matrix.txt.gz ...
```
Check that the series matrix really holds beta values; some submitters upload M-values or detection p-values.

### 2b. Sample sheet

A TSV or CSV with two columns. `sample` must match the beta column names:

```
sample      series
GSM100001   GSE12345
GSM100002   GSE12345
GSM200001   GSE67890
```

`series` can be any batch label: study, slide, centre or platform. For a single homogeneous study you can leave out `--samples`.

## 3. Call compartments

```bash
uv run arrayab call --beta beta.csv.gz --samples samples.tsv --out ab.parquet
```

Each run:
1. keeps open-sea, non-SNP probes on autosomes that are present in your data, in 250 kb bins with at least 3 probes per bin;
2. converts to M-values and centres each series separately;
3. correlates bins with each other and takes the first three components;
4. orients each chromosome so that A = early replication, using the bundled replication timing.

It prints the sample, probe and bin counts and a hint about which component is the compartment axis.

Useful options:

| Option | Default | Meaning |
|---|---|---|
| `--bin-size` | 250000 | bin width in bp (a multiple of 50 kb when using the bundled replication timing) |
| `--min-probes` | 3 | minimum probes per bin |
| `--n-pc` | 3 | components to keep |
| `--track rt.bw` | bundled | your own orientation bigWig. High = late replication by default; add `--a-is-high` if high means A (e.g. an A-positive Hi-C eigenvector) |
| `--no-orient` | | leave signs arbitrary per chromosome |
| `--ref NAME=file.bw` | | add a reference track (e.g. a Hi-C eigenvector) and print ρ with a block-bootstrap 95% CI for each component; repeatable |
| `--out file.tsv` | | write TSV instead of parquet |

### Output: one row per bin

| Column | Meaning |
|---|---|
| `chr`, `start`, `end`, `bin` | position (hg38) |
| `n_probes` | probes used in the bin |
| `compartment` | `A` if `pc1` > 0 else `B` (display only; the split is not forced to 50/50) |
| `pc1`, `pc2`, `pc3` | components, oriented: positive = A |
| `orient_track`, `sign_source` | replication timing per bin (high = early) and which track set the signs |
| `<NAME>` | each `--ref` track, oriented the same way |

## 4. Check it against Hi-C

Hi-C eigenvectors (`compartments.bw`, GRCh38) for many cell lines are on the 4DN portal
(https://data.4dnucleome.org, file type "compartments"). Download one, then:

```bash
uv run arrayab call --beta beta.csv.gz --samples samples.tsv \
    --ref IMR90=IMR_90.compartments.bw --ref GM12878=GM12878.compartments.bw --out ab.parquet
```

```
1000 samples; 136761 open-sea probes in 8390 bins
  pc1 vs IMR90: rho 0.49 [0.46, 0.52]
  pc2 vs IMR90: rho 0.24 [0.20, 0.27]
  pc3 vs IMR90: rho 0.32 [0.28, 0.36]
  pc1 vs GM12878: rho 0.55 [0.51, 0.57]
  ...
  |rho| with probe density (hint for the compartment component): pc1 0.26, pc2 0.10, pc3 0.01
```
This is our run on 1,000 GEO colorectal tumours.

How to read it:
- **Typical values:** ρ ≈ 0.4–0.6 is the typical range for good cohorts (about 0.2 when series are not centred). Replication timing alone usually reaches about 0.7.
- **Which component is the compartment axis:** use the one that tracks Hi-C, usually `pc1`. In some cohorts it is `pc2`; this happened in 7 of our 19 tumour types. Without Hi-C, the probe-density line is a hint only. It picked the right component in 14 of 19 cohorts and was badly wrong once.
- **Confidence intervals:** they come from a block bootstrap (blocks of 20 bins) because neighbouring bins are correlated. A naive CI would be far too narrow.

## 5. Plot

```bash
uv run arrayab plot ab.parquet:"my cohort" --chr chr1 --refs IMR90 --rt --out chr1
uv run arrayab plot a.parquet:colon b.parquet:breast --chr chr2 --zoom 30e6 90e6 --refs IMR90 --out chr2_zoom
```

Each run writes `<out>.png` and `<out>.svg`. A is shown in violet and B in blue. Reference tracks must have been added with `--ref` in the first file.

## 6. Python API

```python
import arrayab as A

beta = A.read_beta("beta.csv.gz")                          # DataFrame, probes x samples
series = A.read_samples("samples.tsv", list(beta.columns))
probes = A.assign_bins(A.filter_probes(A.load_probes(), keep_ids=beta.index))
bins = A.call_compartments(beta.loc[probes.probe].values, probes, series)
bins = A.orient_by_track(bins, A.load_rt(bins), a_is_low=False)   # bundled RT: high = early = A

A.block_bootstrap_spearman(bins.pc1.values, hic_per_bin, bins.chr.values)
scores = A.sample_scores(beta.loc[probes.probe].values, probes, bins, series)   # per-sample PC1 projection
```

## 7. Interpreting the results, and pitfalls

- **What you get:** constitutive A/B structure, shared across tissues.
  - In 19 tumour types the calls matched any cell line's Hi-C about equally well. No type preferred its own tissue.
  - Do not read differences between two cohorts as tissue-specific compartments without independent evidence.
- **Per-sample scores** (`sample_scores`) mostly reflect tumour purity, erosion of partially methylated domains (late-replicating, B-compartment DNA losing methylation) and arm-level copy number. They do not measure a sample's own compartments.
- **Copy number:** on chromosome arms that are gained or lost in many samples, heterogeneous copy number can take over the first component of that arm. Check `pc2`.
- **TADs:** open-sea probes are about 5 per 100 kb, too sparse to resolve TADs or their boundaries.
- **Genome build:** the bundled tables are hg38. If you supply `--probes`, it needs columns `probe chr pos rel snp` in the same build as your tracks.

## 8. Bundled data and how it was made

| File | Content | Source |
|---|---|---|
| `src/arrayab/data/opensea_probes_hg38.tsv.gz` | 645,871 open-sea CpGs (450k, EPIC v1, EPIC v2), hg38, SNP flag (CpG/SBE MAF ≥ 0.01), lift-over check, platforms | `scripts/probes_hg38.R` from the Bioconductor annotation packages `IlluminaHumanMethylation450kanno.ilmn12.hg19`, `IlluminaHumanMethylationEPICanno.ilm10b4.hg19` (both lifted hg19 → hg38) and `IlluminaHumanMethylationEPICv2anno.20a1.hg38`. CpGs mapping to different positions on different platforms (408) were dropped. |
| `src/arrayab/data/rt_hg38_50kb.tsv.gz` | replication timing, log2(early/late), median-centred, mean of 3 cell types, 50 kb, hg38 | 4D Nucleome 2-stage Repli-seq: 4DNFICLK7HFX/4DNFI54YGOGZ (7889SA3.5), 4DNFINLRUPL1/4DNFIJ11D1RS (H1-derived endoderm), 4DNFITPFWDTQ/4DNFI8HG51KP (WTC-11) |
