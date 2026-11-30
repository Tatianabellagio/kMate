# SuSiE-RSS per region for direct_selection_finemap.py. Reads <OUT>/regions.csv; per region:
#   in : <file>.vars.csv (vid, b, se, ...), <file>.R.bin (p x p float64, PSD pairwise-complete founder correlation)
#   out: <file>.susie.csv (vid, pip, coef), <file>.cs.csv (cs, vid, alpha, purity, is_lead, lead_effect),
#        <file>.fit.csv (converged, niter)
# susie_rss(bhat, shat, R, n, var_y, L): effects on the per-allele scale; 95% credible sets with min |r| >= 0.5 (purity
# from R). lead_effect = mu[l, lead] / column scale = the lead's effect given it is the causal one. Stale outputs are
# removed before each fit. env: r_env (susieR, data.table). Usage: Rscript susie_regions.R <OUT dir>
suppressPackageStartupMessages({library(susieR); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); out <- args[1]
L <- 5
R0 <- fread(file.path(out, "regions.csv"))
set.seed(20261113)
for (i in seq_len(nrow(R0))) {
  f <- R0$file[i]
  for (ext in c(".susie.csv", ".cs.csv", ".fit.csv")) if (file.exists(paste0(f, ext))) file.remove(paste0(f, ext))
  v <- fread(paste0(f, ".vars.csv")); p <- nrow(v)
  R <- matrix(readBin(paste0(f, ".R.bin"), "double", n = p * p), p, p)
  fit <- tryCatch(susie_rss(bhat = v$b, shat = v$se, R = R, n = R0$n_eff[i], var_y = R0$var_y[i], L = L, max_iter = 500),
                  error = function(e) { message(f, ": ", conditionMessage(e)); NULL })
  if (is.null(fit)) next
  fwrite(data.table(vid = v$vid, pip = fit$pip, coef = coef(fit)[-1]), paste0(f, ".susie.csv"))
  fwrite(data.table(converged = isTRUE(fit$converged), niter = fit$niter), paste0(f, ".fit.csv"))
  cs <- susie_get_cs(fit, Xcorr = R, coverage = 0.95, min_abs_corr = 0.5)
  if (length(cs$cs)) {
    sc <- fit$X_column_scale_factors
    rows <- rbindlist(lapply(seq_along(cs$cs), function(k) {
      l <- as.integer(sub("^L", "", names(cs$cs)[k])); idx <- cs$cs[[k]]
      a <- fit$alpha[l, idx]; lead <- idx[which.max(a)]
      data.table(cs = names(cs$cs)[k], vid = v$vid[idx], alpha = a, purity = cs$purity$min.abs.corr[k],
                 is_lead = idx == lead, lead_effect = fit$mu[l, lead] / sc[lead])
    }))
    fwrite(rows, paste0(f, ".cs.csv"))
  }
  if (i %% 25 == 0) message(i, "/", nrow(R0), " regions")
}
message("susie done")
