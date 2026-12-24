#!/usr/bin/env Rscript
# Build the bundled probe table (src/arrayab/data/probes_hg38.tsv.gz) from Bioconductor annotation packages:
#   450k  IlluminaHumanMethylation450kanno.ilmn12.hg19   (hg19 -> hg38 liftOver)
#   EPIC  IlluminaHumanMethylationEPICanno.ilm10b4.hg19  (hg19 -> hg38 liftOver)
#   EPICv2 IlluminaHumanMethylationEPICv2anno.20a1.hg38  (native hg38; IDs keep the _XXnn suffix)
# SNP flag = minfi::dropLociWithSnps default (CpG or SBE SNP with MAF >= 0.01).
# Usage: Rscript scripts/probes_hg38.R hg19ToHg38.over.chain probes_hg38.tsv
# (chain: https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz, gunzipped)
suppressMessages({library(minfi); library(rtracklayer)})
a <- commandArgs(TRUE); chain <- import.chain(a[1])
snpflag <- function(x) (!is.na(x$CpG_maf) & x$CpG_maf >= 0.01) | (!is.na(x$SBE_maf) & x$SBE_maf >= 0.01)
lift <- function(pkg, platform) {
  suppressMessages(library(pkg, character.only = TRUE)); x <- getAnnotation(get(pkg))
  gr <- GRanges(x$chr, IRanges(x$pos, width = 1)); lo <- liftOver(gr, chain); ok <- lengths(lo) == 1
  l <- unlist(lo[ok]); chr <- rep(NA_character_, nrow(x)); pos <- rep(NA_integer_, nrow(x))
  chr[ok] <- as.character(seqnames(l)); pos[ok] <- start(l)
  # same-chromosome check after liftover: chr_orig is hg19 chromosome
  data.frame(probe = rownames(x), chr = chr, pos = pos, chr_orig = x$chr, rel = x$Relation_to_Island,
             snp = snpflag(x), platform = platform)
}
p450 <- lift("IlluminaHumanMethylation450kanno.ilmn12.hg19", "450k")
pepic <- lift("IlluminaHumanMethylationEPICanno.ilm10b4.hg19", "EPICv1")
suppressMessages(library(IlluminaHumanMethylationEPICv2anno.20a1.hg38))
v <- getAnnotation(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
pv2 <- data.frame(probe = rownames(v), chr = v$chr, pos = v$pos, chr_orig = v$chr, rel = v$Relation_to_Island,
                  snp = snpflag(v), platform = "EPICv2")
out <- rbind(p450, pepic, pv2)
write.table(out, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat(table(out$platform), "\n")
