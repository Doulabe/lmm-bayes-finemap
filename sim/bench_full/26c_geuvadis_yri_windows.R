# ==============================================================================
# 26c_geuvadis_yri_windows.R
# Yoruba genotypes of the eight cis windows, read by 102_ and 103_. The windows
# are those of the European files written by 26_geuvadis_eqtl.R (run it first).
# Two sources were used for the manuscript:
#   chromosomes 1, 5, 6, 7    GEUVADIS genotype release (E-GEUV-1), 89 individuals,
#                             SNPs with a missing Yoruba genotype dropped
#   chromosomes 12, 17, 19    1000 Genomes phase 3, the 87 of these individuals
#                             present in that release
# Scripts 102_ and 103_ keep the 87 individuals common to both sources.
#
# The E-GEUV-1 files are plain gzip and cannot be indexed: each one is read from
# its start to the end of the window, which takes time on a slow connection.
# GEUVADIS_VCF and TGP_VCF (%s = chromosome) replace the two remote sources. The
# first must be a URL accepted by curl (file:///... for a local copy).
# Needs curl, awk and bcftools.
#
# Output: data/geuvadis/loci_yri/<gene>.gt (POS and one genotype per individual),
#         and <gene>.samples (order of the individuals) for the second source
# Usage:  Rscript sim/bench_full/26c_geuvadis_yri_windows.R [gene ...]
# ==============================================================================
D   <- "data/geuvadis"; OUT <- file.path(D, "loci_yri"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
GEU <- Sys.getenv("GEUVADIS_VCF", "http://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/GEUV/E-GEUV-1/genotypes/GEUVADIS.chr%s.PH1PH2_465.IMPFRQFILT_BIALLELIC_PH.annotv2.genotypes.vcf.gz")
TGP <- Sys.getenv("TGP_VCF", "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
CHR <- c(ENSG00000164308 = 5, ENSG00000197728 = 12, ENSG00000166750 = 17, ENSG00000203875 = 6,
         ENSG00000198468 = 1, ENSG00000124587 = 6, ENSG00000230658 = 7, ENSG00000174652 = 19)
a <- commandArgs(trailingOnly = TRUE); if (length(a)) { stopifnot(a %in% names(CHR)); CHR <- CHR[a] }
Y89 <- readLines(file.path(D, "geuvadis_yri_overlap.txt")); S87 <- file.path(D, "geuvadis_yri87_1000g.txt")

for (tag in names(CHR)) {
  chr <- CHR[[tag]]; out <- file.path(OUT, paste0(tag, ".gt")); tmp <- tempfile(fileext = ".vcf")
  p <- as.integer(sub("\t.*", "", readLines(file.path(D, "loci", paste0(tag, ".gt"))))); lo <- p[1L]; hi <- p[length(p)]
  if (chr %in% c(1, 5, 6, 7)) {
    system(sprintf("curl -s %s | gzip -dc 2>/dev/null | awk -F'\\t' -v lo=%d -v hi=%d '/^#/ {print; next} $2 > hi {exit} $2 >= lo' > %s",
                   shQuote(sprintf(GEU, chr)), lo, hi, shQuote(tmp)))
  } else {
    system(sprintf("bcftools view -r %d:%d-%d -S %s %s > %s", chr, lo, hi, shQuote(S87), shQuote(sprintf(TGP, chr)), shQuote(tmp)))
  }
  ids <- system(sprintf("bcftools query -l %s 2>/dev/null", shQuote(tmp)), intern = TRUE); if (!length(ids)) stop(tag, ": no genotype read")
  L <- strsplit(system(sprintf("bcftools view -m2 -M2 -v snps %s 2>/dev/null | bcftools query -f '%%POS[\\t%%GT]\\n' 2>/dev/null", shQuote(tmp)), intern = TRUE), "\t", fixed = TRUE)
  if (!length(L)) stop(tag, ": no SNP in the window")
  if (chr %in% c(1, 5, 6, 7)) {
    col <- 1L + match(Y89, ids); stopifnot(!anyNA(col)); L <- lapply(L, function(r) r[c(1L, col)])
    L <- L[!vapply(L, function(r) any(r %in% c(".", "./.", ".|.")), logical(1))]
  } else writeLines(ids, file.path(OUT, paste0(tag, ".samples")))
  writeLines(vapply(L, paste, "", collapse = "\t"), out); unlink(tmp)
  cat(sprintf("%s chr%d:%d-%d: %d SNPs, %d individuals\n", tag, chr, lo, hi, length(L), length(L[[1L]]) - 1L))
}
