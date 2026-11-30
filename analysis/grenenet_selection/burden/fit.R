# The SV burden model, fitted to one burden table (results/<table>.csv from build_tables.py).
#
#   y ~ snp_cds + every burden + long_read + every burden : garden_temp + origin_temp + origin_temp : garden_temp
#       + (1 | garden) + (1 | kinship) + (0 + each burden | garden) + (0 + origin_temp | garden)
#
# y is a founder's log relative fitness in a garden; burdens and snp_cds are counts of minor alleles carried, z-scored over
# the founders fitted; garden_temp and origin_temp are mean annual temperature (BIO1) centred on the gardens and on the
# founders; kinship is the SNP genomic relationship matrix. Fitted by REML with lme4qtl::relmatLmer.
#
# Usage: Rscript fit.R table=model1 [out=NAME] [subset=longread|shortread] [trim=TERM:hi|lo|both:PCT] [perm=SEED] [per_garden=TERM]
#   subset  fit one genotyping route only (long_read is then constant and dropped)
#   trim    drop the founders in the top / bottom / both PCT% of a burden (a term, or `load` = all burdens summed)
#   perm    shuffle which temperature belongs to which garden (the null of the temperature interactions); only the
#           coefficients are written, to results/perm/<out>/<seed>.csv
#   per_garden  instead of the joint model, fit each garden on its own (y ~ the same burdens and covariates, without the
#           temperature terms and garden effects, + (1 | kinship)) and write TERM's estimate per garden to
#           results/fits/<out>/per_garden.csv. The garden slopes of the joint model cannot show this: they are shrunk
#           towards its fitted line, entirely so when their variance is estimated at zero.
# Writes results/fits/<out>/: coef.csv (estimate, se, z, p and the effect in % fitness per carried event with its 95% CI:
# 100 x the change in log fitness, so % only approximately; for a burden's interaction, % per carried event per degree C
# of garden temperature, garden_temp being centred and not scaled),
# varcomp.csv, vcov.csv, garden.csv (each garden's slope for each burden: fixed part + its random slope),
# convergence.txt ("converged" or lme4's gradient message after the restarts).
suppressMessages({library(lme4); library(lme4qtl)})
arg <- function(k, d = "") { a <- grep(paste0("^", k, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub("^[^=]*=", "", a) else d }
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
panel <- Sys.getenv("KMATE_PANEL", "arch3v2"); stopifnot(panel %in% c("arch3", "arch3v2"))     # panel version, as lib.py
R <- file.path(here, paste0("results", if (panel == "arch3") "" else paste0("_", panel)))   # results/ or results_arch3v2/
table <- arg("table"); out <- arg("out", table); subset <- arg("subset"); trim <- arg("trim"); perm <- arg("perm")

F <- read.csv(file.path(R, "founders.csv"), colClasses = c(founder = "character"))
B <- read.csv(file.path(R, paste0(table, ".csv")), colClasses = c(founder = "character"))
Y <- read.csv(file.path(R, "fitness.csv"), colClasses = c(founder = "character"))
K <- as.matrix(read.csv(file.path(R, "kinship.csv"), row.names = 1, check.names = FALSE))           # founder_snps.py
stopifnot(identical(F$founder, B$founder))
burdens <- setdiff(names(B), "founder")
D <- merge(F, B, by = "founder")

# which founders are fitted
if (nzchar(subset)) D <- D[D$long_read == (subset == "longread"), ]
if (nzchar(trim)) {
  t3 <- strsplit(trim, ":")[[1]]; v <- if (t3[1] == "load") rowSums(D[burdens]) else D[[t3[1]]]; q <- as.numeric(t3[3]) / 100
  keep <- rep(TRUE, nrow(D))
  if (t3[2] %in% c("hi", "both")) keep <- keep & v <= quantile(v, 1 - q)
  if (t3[2] %in% c("lo", "both")) keep <- keep & v >= quantile(v, q)
  D <- D[keep, ]
}
cat(sprintf("%s: %d founders, %d burdens%s%s\n", out, nrow(D), length(burdens), if (nzchar(subset)) paste0(", ", subset) else "",
            if (nzchar(trim)) paste0(", trim ", trim) else ""))

# predictors: counts z-scored over the fitted founders; the per-event divisor is the SD of the count
z <- function(v) (v - mean(v)) / sd(v)
per_sd <- sapply(c("snp_cds", burdens), function(t) sd(D[[t]]))
for (t in c("snp_cds", burdens)) D[[t]] <- z(D[[t]])
D$origin_temp <- D$origin_bio1 - mean(D$origin_bio1)
L <- merge(Y, D, by = "founder")
gardens <- unique(L[, c("garden", "garden_bio1")])
if (nzchar(perm)) { set.seed(as.integer(perm)); gardens$garden_bio1 <- sample(gardens$garden_bio1) }
L$garden_temp <- gardens$garden_bio1[match(L$garden, gardens$garden)] - mean(gardens$garden_bio1)
L$kin <- L$founder; L$garden <- factor(L$garden)
K <- K[unique(L$founder), unique(L$founder)]

pg <- arg("per_garden")
if (nzchar(pg)) {
  stopifnot(pg %in% c("snp_cds", burdens), !nzchar(subset), !nzchar(trim), !nzchar(perm))
  f1 <- as.formula(paste("y ~", paste(c("snp_cds", burdens, "long_read", "origin_temp"), collapse = " + "), "+ (1 | kin)"))
  G <- do.call(rbind, lapply(levels(L$garden), function(g) {
    d <- droplevels(L[L$garden == g, ])
    s <- summary(relmatLmer(f1, data = d, relmat = list(kin = K[d$founder, d$founder]), REML = TRUE))$coefficients
    data.frame(term = pg, garden = g, garden_bio1 = d$garden_bio1[1], n = nrow(d), estimate = s[pg, 1], se = s[pg, 2])
  }))
  G$per_event <- 100 / unname(per_sd[pg]); G$pct <- G$estimate * G$per_event
  G$pct_lo <- (G$estimate - 1.96 * G$se) * G$per_event; G$pct_hi <- (G$estimate + 1.96 * G$se) * G$per_event
  O <- file.path(R, "fits", out); dir.create(O, recursive = TRUE, showWarnings = FALSE)
  stopifnot(nrow(G) == nrow(gardens)); write.csv(G, file.path(O, "per_garden.csv"), row.names = FALSE)
  quit(save = "no")
}

# origin_temp before the interactions, so lme4 names every interaction "<term>:garden_temp"
fixed <- c("snp_cds", burdens, if (!nzchar(subset)) "long_read", "origin_temp", paste0(c(burdens, "origin_temp"), ":garden_temp"))
random <- c("(1 | garden)", "(1 | kin)", sprintf("(0 + %s | garden)", burdens), "(0 + origin_temp | garden)")
form <- as.formula(paste("y ~", paste(fixed, collapse = " + "), "+", paste(random, collapse = " + ")))
m <- relmatLmer(form, data = L, relmat = list(kin = K), REML = TRUE)
stopifnot(all(paste0(c(burdens, "origin_temp"), ":garden_temp") %in% names(fixef(m))))
# lme4's gradient check can flag a fit the optimiser stopped just short of; restart it from where it stopped
# (?lme4::convergence), at most four times, then once with the bobyqa optimiser. Messages other than the gradient
# check (singular fits) are left as they are.
grad_msg <- function(m) grep("failed to converge", m@optinfo$conv$lme4$messages, value = TRUE)
for (k in 1:4) if (length(grad_msg(m))) {
  cat("restart from the fitted variance parameters:", grad_msg(m), "\n")
  m <- relmatLmer(form, data = L, relmat = list(kin = K), REML = TRUE, start = list(theta = getME(m, "theta")))
}
optimizer <- "nloptwrap"                                                     # lme4's default
if (length(grad_msg(m))) {                                                   # still flagged: a second optimiser from there
  cat("bobyqa from the fitted variance parameters:", grad_msg(m), "\n")
  m <- relmatLmer(form, data = L, relmat = list(kin = K), REML = TRUE, start = list(theta = getME(m, "theta")),
                  control = lmerControl(optimizer = "bobyqa")); optimizer <- "bobyqa"
}
s <- summary(m)$coefficients
C <- data.frame(term = rownames(s), estimate = s[, 1], se = s[, 2], z = s[, 3], p = 2 * pnorm(-abs(s[, 3])))
conv <- paste(if (length(grad_msg(m))) paste(grad_msg(m), collapse = "; ") else "converged", "| optimiser", optimizer)
cat(sprintf("fitted: %s; singular = %s\n", conv, isSingular(m)))

if (nzchar(perm)) {
  dir.create(file.path(R, "perm", out), recursive = TRUE, showWarnings = FALSE)
  write.csv(C[, c("term", "estimate", "se", "z")], file.path(R, "perm", out, paste0(perm, ".csv")), row.names = FALSE)
  quit(save = "no")
}
base <- sub(":garden_temp$", "", C$term)
C$per_event <- ifelse(base %in% names(per_sd), 100 / per_sd[base], NA)        # NA for terms that are not counts
C$pct <- C$estimate * C$per_event
C$pct_lo <- (C$estimate - 1.96 * C$se) * C$per_event; C$pct_hi <- (C$estimate + 1.96 * C$se) * C$per_event
O <- file.path(R, "fits", out); dir.create(O, recursive = TRUE, showWarnings = FALSE)
write.csv(C, file.path(O, "coef.csv"), row.names = FALSE)
writeLines(c(table, subset, trim), file.path(O, "table.txt"))           # what was fitted (read by tests.py)
writeLines(conv, file.path(O, "convergence.txt"))
write.csv(as.data.frame(VarCorr(m))[, c("grp", "var1", "vcov")], file.path(O, "varcomp.csv"), row.names = FALSE)
write.csv(as.matrix(vcov(m)), file.path(O, "vcov.csv"))
fe <- fixef(m); rg <- ranef(m, condVar = TRUE)$garden; pv <- attr(rg, "postVar"); x <- gardens$garden_bio1 - mean(gardens$garden_bio1)
G <- do.call(rbind, lapply(setdiff(names(rg), "(Intercept)"), function(t) {
  k <- match(t, names(rg)); ix <- match(rownames(rg), gardens$garden)
  data.frame(term = t, garden = rownames(rg), garden_bio1 = gardens$garden_bio1[ix],
             fixed_part = fe[t] + (if (paste0(t, ":garden_temp") %in% names(fe)) fe[paste0(t, ":garden_temp")] * x[ix] else 0),
             slope_blup = rg[[t]], cond_sd = if (is.list(pv)) sqrt(pv[[k]][1, 1, ]) else sqrt(pv[k, k, ]), row.names = NULL)
}))
G$total <- G$fixed_part + G$slope_blup
write.csv(G, file.path(O, "garden.csv"), row.names = FALSE)
cat("done\n")
