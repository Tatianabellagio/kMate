# Scratch: the load + placement share model of archive_burden/.../sv_burden_enrichment_count.ipynb (PARAM=share, BURDEN_MODE=count),
# on the current burden tables. Read-only on the project; writes only to this folder.
#   y ~ snp_cds + sv_load + sv_enr_<ctx> + long_read + origin_temp + (load, enr, origin_temp) : garden_temp
#     + (1 | garden) + (1 | kin) + (0 + each load/enr | garden) + (0 + origin_temp | garden)
# sv_load = z(total carried). Share z-scored per context; sv_enr_<ctx> = z(share ctx) - z(share dropped): sum-to-zero coding.
# % per event: 100 / (sd(share) x median total carried) for a share, 100 / sd(total) for load, as the notebook's VPS.
# Usage: Rscript enrich_fit.R panel=arch3v2|arch3 drop=intergenic|CDS
suppressMessages({library(lme4); library(lme4qtl)})
arg <- function(k, d = "") { a <- grep(paste0("^", k, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub("^[^=]*=", "", a) else d }
panel <- arg("panel"); drop <- arg("drop"); tag <- paste0(panel, "_drop", drop); stopifnot(panel %in% c("arch3", "arch3v2"))
R <- file.path("/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/burden", if (panel == "arch3") "results" else "results_arch3v2")
OUT <- "/global/scratch/users/tbellg/claude_scratch/fig2_fig3_split_20261030/enrich"
F <- read.csv(file.path(R, "founders.csv"), colClasses = c(founder = "character")); B <- read.csv(file.path(R, "model1.csv"), colClasses = c(founder = "character"))
Y <- read.csv(file.path(R, "fitness.csv"), colClasses = c(founder = "character")); K <- as.matrix(read.csv(file.path(R, "kinship.csv"), row.names = 1, check.names = FALSE))
stopifnot(identical(F$founder, B$founder), nrow(F) == 231, !(panel == "arch3v2" && 33 %in% Y$garden))
CTX <- c("CDS", "UTR", "intron", "TE", "promoter", "intergenic"); stopifnot(drop %in% CTX, setequal(paste0("sv_", CTX), setdiff(names(B), "founder")))
z <- function(v) (v - mean(v)) / sd(v)
car <- as.matrix(B[, paste0("sv_", CTX)]); colnames(car) <- CTX; tot <- rowSums(car); sh <- car / tot; stopifnot(all(abs(rowSums(sh) - 1) < 1e-9), all(tot > 0))
D <- F; D$snp_z <- z(D$snp_cds); D$sv_load <- z(tot); SH <- apply(sh, 2, z); KEEP <- setdiff(CTX, drop)
for (cc in KEEP) D[[paste0("sv_enr_", cc)]] <- SH[, cc] - SH[, drop]
D$origin_temp <- D$origin_bio1 - mean(D$origin_bio1); terms <- c("sv_load", paste0("sv_enr_", KEEP))
L <- merge(Y, D, by = "founder"); g <- unique(L[, c("garden", "garden_bio1")]); L$garden_temp <- L$garden_bio1 - mean(g$garden_bio1); L$kin <- L$founder; L$garden <- factor(L$garden); K <- K[unique(L$founder), unique(L$founder)]
cat(sprintf("%s: %d rows, %d gardens, total carried median %.0f sd %.1f; cor among shares %.2f to %.2f\n", tag, nrow(L), nrow(g), median(tot), sd(tot), min(cor(sh)[upper.tri(cor(sh))]), max(cor(sh)[upper.tri(cor(sh))])))
X <- as.matrix(cbind(D$snp_z, D[, terms], D$long_read * 1, D$origin_temp)); cat("VIF of load + five shares + covariates:", round(diag(solve(cor(X))), 2), "\n")
fx <- c("snp_z", terms, "long_read", "origin_temp", paste0(c(terms, "origin_temp"), ":garden_temp"))
rd <- c("(1 | garden)", "(1 | kin)", sprintf("(0 + %s | garden)", terms), "(0 + origin_temp | garden)")
form <- as.formula(paste("y ~", paste(fx, collapse = " + "), "+", paste(rd, collapse = " + ")))
m <- relmatLmer(form, data = L, relmat = list(kin = K), REML = TRUE)
gm <- function(m) grep("failed to converge", m@optinfo$conv$lme4$messages, value = TRUE)
for (i in 1:4) if (length(gm(m))) m <- relmatLmer(form, data = L, relmat = list(kin = K), REML = TRUE, start = list(theta = getME(m, "theta")))
opt <- "nloptwrap"; if (length(gm(m))) { m <- relmatLmer(form, data = L, relmat = list(kin = K), REML = TRUE, start = list(theta = getME(m, "theta")), control = lmerControl(optimizer = "bobyqa")); opt <- "bobyqa" }
s <- summary(m)$coefficients; C <- data.frame(term = rownames(s), estimate = s[, 1], se = s[, 2], z = s[, 3], p = 2 * pnorm(-abs(s[, 3])), row.names = NULL)
vps <- c(setNames(apply(sh, 2, sd) * median(tot), paste0("sv_enr_", CTX)), sv_load = sd(tot), snp_z = sd(F$snp_cds))
b <- sub(":garden_temp$", "", C$term); C$pct <- C$estimate * 100 / vps[b]; C$pct_lo <- (C$estimate - 1.96 * C$se) * 100 / vps[b]; C$pct_hi <- (C$estimate + 1.96 * C$se) * 100 / vps[b]
C$vps <- vps[b]; C$run <- tag; C$conv <- if (length(gm(m))) "gradient flag" else "converged"; C$optimiser <- opt; C$singular <- isSingular(m); C$logLik <- as.numeric(logLik(m))
vc <- as.data.frame(VarCorr(m))[, c("grp", "var1", "vcov")]; write.csv(C, file.path(OUT, paste0("coef_", tag, ".csv")), row.names = FALSE); write.csv(vc, file.path(OUT, paste0("varcomp_", tag, ".csv")), row.names = FALSE)
print(C[, c("term", "estimate", "se", "p", "pct", "pct_lo", "pct_hi", "conv", "singular")], digits = 4)
