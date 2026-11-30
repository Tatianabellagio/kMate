# Export the 1001 Genomes rosette transcriptome (TG_data_20180606.Rdata, TG.genes$log2: 27,655 genes x 874 samples,
# the matrix expr_1001T_gene_summary.csv's mean_log2 is the row mean of) as a gene x sample table, with the sample
# accession IDs (TG.meta$index) and batch, for `_cds_sv_carrier_expression.py`. r_env. Compute node.
load("/global/scratch/projects/fc_moilab/tbellg/kmate/data/eqtl/TG_data_20180606.Rdata")
out <- "/global/scratch/projects/fc_moilab/tbellg/kmate/data/eqtl"
m <- TG.genes$log2; rownames(m) <- TG.genes$names; colnames(m) <- paste0("s", seq_len(ncol(m)))
con <- gzfile(file.path(out, "TG_genes_log2.tsv.gz"), "w")
write.table(data.frame(gene = rownames(m), round(m, 4), check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
write.csv(data.frame(sample = colnames(m), accession = TG.meta$index, batch = as.character(TG.meta$batch_comb)),
          file.path(out, "TG_genes_log2_samples.csv"), row.names = FALSE)
cat("wrote", nrow(m), "genes x", ncol(m), "samples\n")
