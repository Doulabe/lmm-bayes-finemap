# ==============================================================================
# 00b_prepare_1000g_panels.R
# Builds the two 1000 Genomes panels of the semi-synthetic experiment from the
# phase-3 release (GRCh37): 503 EUR individuals, chromosome 1, 50.0-51.5 Mb
# (m = 1,493) and chromosome 6, 44.0-45.0 Mb (m = 2,143).
#
# The panels contain the biallelic SNPs with EUR MAF >= 0.05 that are also
# present in the PolyFun file of per-SNP heritabilities (snpvar_meta). The retained
# variants are listed in data/1000g/locus_chr*_variants.csv with their number of
# alternate alleles in the 503 individuals, so that the PolyFun file is not needed.
# The script stops if a variant is missing or if an allele count differs.
#
# Input : data/1000g/eur_samples.txt, data/1000g/locus_chr{1,6}_variants.csv (shipped)
#         genotypes read by region with bcftools from TGP_VCF, a path or URL in
#         which %s is the chromosome (default: 1000 Genomes FTP site)
# Output: data/1000g/locus_chr{1,6}_1000g.rds, a list with G (n x m dosages of the
#         alternate allele), R (correlation matrix) and pos
# Usage:  Rscript sim/bench_full/00b_prepare_1000g_panels.R
# ==============================================================================
D    <- "data/1000g"
VCF  <- Sys.getenv("TGP_VCF", "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
SAMP <- file.path(D, "eur_samples.txt")
WIN  <- list(chr1 = c(50000000L, 51500000L), chr6 = c(44000000L, 45000000L))
gt2d <- function(v) { d <- integer(length(v)); d[v %in% c("0|1", "1|0", "0/1", "1/0")] <- 1L; d[v %in% c("1|1", "1/1")] <- 2L; d }

for (locus in names(WIN)) {
  chr <- sub("chr", "", locus); src <- sprintf(VCF, chr); ids <- readLines(SAMP)
  V <- read.csv(file.path(D, sprintf("locus_%s_variants.csv", locus)))
  sub_cmd <- sprintf("bcftools view -r %s:%d-%d -S %s -m2 -M2 -v snps %s", chr, WIN[[locus]][1], WIN[[locus]][2], shQuote(SAMP), shQuote(src))
  tmp <- tempfile(fileext = ".vcf"); if (system(sprintf("%s > %s", sub_cmd, shQuote(tmp))) != 0L) stop("bcftools failed on ", src)
  ord <- system(sprintf("bcftools query -l %s", shQuote(tmp)), intern = TRUE); stopifnot(setequal(ord, ids))
  sp  <- strsplit(system(sprintf("bcftools query -f '%%POS[\\t%%GT]\\n' %s", shQuote(tmp)), intern = TRUE), "\t", fixed = TRUE)
  pos <- as.integer(vapply(sp, `[`, "", 1L)); keep <- pos %in% V$pos
  G   <- vapply(sp[keep], function(r) gt2d(r[-1L]), integer(length(ord))); pos <- pos[keep]
  # a position can carry two biallelic records: the allele count identifies the retained one
  j <- match(paste(V$pos, V$alt_count), paste(pos, colSums(G)))
  if (anyNA(j)) stop(locus, ": ", sum(is.na(j)), " variant(s) missing or with another allele count")
  G <- G[match(ids, ord), j, drop = FALSE]; rownames(G) <- ids
  saveRDS(list(G = G, R = cor(G), pos = V$pos), file.path(D, sprintf("locus_%s_1000g.rds", locus)))
  cat(sprintf("%s: n = %d, m = %d\n", locus, nrow(G), ncol(G))); unlink(tmp)
}
