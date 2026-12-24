#!/usr/bin/env Rscript
# Probe table for array A/B compartments: 450k open-sea probes, hg19 -> hg38 (liftOver), SNP flags.
# SNP rule = minfi::dropLociWithSnps default (CpG or SBE SNP with MAF >= 0.01).
# Usage: Rscript scripts/probes_hg38.R <hg19ToHg38.over.chain (unzipped)> <out.tsv>
suppressMessages({library(minfi); library(IlluminaHumanMethylation450kanno.ilmn12.hg19); library(rtracklayer)})
a <- commandArgs(TRUE)
ann <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
snp <- (!is.na(ann$CpG_maf) & ann$CpG_maf >= 0.01) | (!is.na(ann$SBE_maf) & ann$SBE_maf >= 0.01)
gr <- GRanges(ann$chr, IRanges(ann$pos, width = 1)); names(gr) <- rownames(ann)
lo <- liftOver(gr, import.chain(a[1])); ok <- lengths(lo) == 1; l <- unlist(lo[ok])
out <- data.frame(probe = names(gr), chr19 = ann$chr, pos19 = ann$pos, rel = ann$Relation_to_Island, snp = snp,
                  chr = NA_character_, pos = NA_integer_)
out$chr[ok] <- as.character(seqnames(l)); out$pos[ok] <- start(l)
write.table(out, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat("probes", nrow(out), "lifted", sum(ok), "snp", sum(snp), "\n")
