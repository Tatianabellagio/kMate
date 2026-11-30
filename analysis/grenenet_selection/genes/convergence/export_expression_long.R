# What the carrier-level expression tests need beyond `lib.expression` (the project's one gene-level matrix):
#   expr_isoforms.csv  isoform-level CPM (TG.trans$raw, batch MU dropped) of the given genes, long format (id, acc,
#                      value), for the splicing test (isoform shares; carrier_expression_test.py)
#   expr_control.csv   the ids of the lineage-control genes: n_random genes drawn (seed 1) among those with median
#                      CPM > 5 over the non-MU samples; their values are read from `lib.expression`
# Usage: Rscript export_expression_long.R <n_random> AGI ...   Writes data/eqtl/ (gitignored). r_env.
args <- commandArgs(trailingOnly = TRUE); nrand <- as.integer(args[1]); agis <- args[-1]
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
eq <- file.path(normalizePath(file.path(here, "..", "..", "..", "..")), "data", "eqtl")
e <- new.env(); load(file.path(eq, "TG_data_20180606.Rdata"), envir = e)
g <- get("TG.genes", e); tr <- get("TG.trans", e); m <- get("TG.meta", e)
keep <- m$batch_comb != "MU"; acc <- m$index[keep]
gn <- as.character(g$names); tn <- as.character(tr$names)
ti <- which(sub("\\.[0-9]+$", "", tn) %in% agis)
write.csv(data.frame(id = rep(tn[ti], times = sum(keep)), acc = rep(acc, each = length(ti)),
                     value = as.vector(tr$raw[ti, keep, drop = FALSE])), file.path(eq, "expr_isoforms.csv"), row.names = FALSE)
set.seed(1)
expressed <- which(apply(g$raw[, keep], 1, median) > 5)
write.csv(data.frame(id = gn[sample(expressed, nrand)]), file.path(eq, "expr_control.csv"), row.names = FALSE)
cat("isoforms", length(ti), "| control genes", nrand, "\n")
