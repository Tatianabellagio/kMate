# The project's one expression matrix (1001 Genomes rosettes, TG_data_20180606.Rdata), read only through
# `lib.expression()`, which averages each accession's replicate libraries (on this CPM scale).
#
#   1. CPM                    TG.genes$raw (every sample sums to 1e6; 0 = no reads)
#   2. gene-length factor     per gene and sample, log2 units: TG.genes$log2 - log2(CPM), known where the sample is
#                             >= 1 CPM; below 1 CPM the gene's median factor
#   3. batch factor           per gene x batch, log2 units: the lab's batch shift, TG.genes$d_log2_batch - TG.genes$log2
#                             (the same number in every sample of a gene x batch), minus its mean over the gene's
#                             samples, so the correction moves batches relative to each other and leaves the gene's own
#                             level in place (as limma::removeBatchEffect and ComBat do). d_log2_batch itself is also
#                             centred on each gene's mean (mean 0 per gene): a deviation, not an expression level. 0 (no
#                             correction) where the gene is below 1 CPM in every sample of the batch
#   value = CPM x 2^(length factor + batch factor)    multiplications only: 0 stays 0, nothing set to NA
#   4. batch MU dropped
# Checks (asserted), over the samples >= 1 CPM where the lab has values: log2(value) = d_log2_batch + one constant per
# gene (every within-gene comparison is the lab's: SHARE/TUTORIALS/example_load_1001expression.R, which leaves every
# sample below 1 CPM as NA instead), and the gene's mean log2(value) = its mean TG.genes$log2 (its published level).
# Writes to data/eqtl/: TG_genes_cpm_noMU.tsv.gz (genes x the 556 non-MU samples, named s<i>), TG_samples.csv (sample,
# accession, batch; all 874 samples), expr_1001T_gene_summary_cpm.csv (gene; over the non-MU samples: mean_log2 = mean
# of log2(value + 1), median_cpm, frac_detected = share > 0, frac_expr_noMU = share >= 5). r_env, compute node (~32 GB).
out <- "/global/scratch/projects/fc_moilab/tbellg/kmate/data/eqtl"
load(file.path(out, "TG_data_20180606.Rdata"))
cpm   <- TG.genes$raw                                         # 1. CPM
batch <- as.character(TG.meta$batch_comb)
stopifnot(all(abs(colSums(cpm) - 1e6) < 1))

len <- TG.genes$log2 - log2(cpm)                              # 2. gene-length factor, NA below 1 CPM
gene_len <- apply(len, 1, median, na.rm = TRUE)
gene_len[is.na(gene_len)] <- median(gene_len, na.rm = TRUE)   #    genes never >= 1 CPM: the median gene
len[is.na(len)] <- gene_len[row(len)[is.na(len)]]

shift <- TG.genes$d_log2_batch - TG.genes$log2                # 3. batch factor: the lab's shift, one number per gene x batch,
centre <- rowMeans(shift, na.rm = TRUE)                       #    minus its mean over the gene's samples (the lab's centring)
bf <- matrix(0, nrow(cpm), ncol(cpm))
for (b in unique(batch)) {
  j <- batch == b
  f <- rowMeans(shift[, j, drop = FALSE], na.rm = TRUE) - centre; f[is.nan(f)] <- 0
  bf[, j] <- f
}

x <- cpm * 2^(len + bf)

has <- !is.na(TG.genes$d_log2_batch)                         # checks, over the samples where the lab has values
diff <- log2(x) - TG.genes$d_log2_batch; diff[!has] <- NA     # (a) log2(value) - d_log2_batch: one constant per gene
dev_a <- max(apply(diff, 1, function(v) if (all(is.na(v))) 0 else diff(range(v, na.rm = TRUE))))
lv <- log2(x); lv[!has] <- NA                                 # (b) the gene's mean = its mean published log2
dev_b <- max(abs(rowMeans(lv, na.rm = TRUE) - rowMeans(TG.genes$log2, na.rm = TRUE)), na.rm = TRUE)
cat("max spread of log2(value) - d_log2_batch within a gene:", dev_a, "; max |gene mean - published mean log2|:", dev_b, "\n")
stopifnot(dev_a < 1e-8, dev_b < 1e-8)

keep <- batch != "MU"                                         # 4. drop batch MU
x <- x[, keep]; rownames(x) <- TG.genes$names; colnames(x) <- paste0("s", which(keep))
con <- gzfile(file.path(out, "TG_genes_cpm_noMU.tsv.gz"), "w")
write.table(data.frame(gene = rownames(x), signif(x, 10), check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
write.csv(data.frame(sample = paste0("s", seq_along(batch)), accession = TG.meta$index, batch = batch),
          file.path(out, "TG_samples.csv"), row.names = FALSE)
write.csv(data.frame(gene = TG.genes$names, mean_log2 = rowMeans(log2(x + 1)), median_cpm = apply(x, 1, median),
                     frac_detected = rowMeans(x > 0), frac_expr_noMU = rowMeans(x >= 5)),
          file.path(out, "expr_1001T_gene_summary_cpm.csv"), row.names = FALSE)
cat("wrote TG_genes_cpm_noMU.tsv.gz:", nrow(x), "genes x", ncol(x), "samples; NA:", sum(is.na(x)), "; exactly 0:", round(mean(x == 0), 4), "\n")
