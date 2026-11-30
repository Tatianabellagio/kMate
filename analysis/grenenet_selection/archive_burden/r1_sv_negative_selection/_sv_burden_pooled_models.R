# Sensitivity analysis: the founder burden models with insertions and deletions POOLED per context.
#
# Why. INS and DEL are defined relative to Col-0, not ancestral/derived (the SFS in Figure 1 is folded
# for exactly that reason), so a reviewer can reasonably ask whether splitting them is justified or
# whether one "SV burden" per context is the honest unit. This refits the final models with
# sv_<ctx> = (ins carried + del carried) / (ins called + del called), everything else identical to
# _sv_burden_final_models.R: same response, same covariates, same kinship, same random-effect
# structure, same REML/ML and LRT scheme.
#
# Read it as a sensitivity analysis, NOT a replacement: pooling is only the right unit if the two
# classes have the same effect. The companion script `_sv_burden_class_contrast.R` tests that
# directly (H0: beta_ins = beta_del within a context) on the split model; if the classes differ, the
# pooled coefficient is a weighted average of two different effects, with weights set by how many
# events of each class exist (2.4x more insertions than deletions), not by biology.
#
# Model 1p: y ~ snp_CDS + sv_CDS + sv_TE + sv_promoter + sv_intergenic + cactus
#               + (1 | garden) + (1 | kin) + (1 | fid)
#               + (0 + sv_CDS | garden) + (0 + sv_TE | garden) + (0 + sv_promoter | garden)
# Model 2p: Model 1p + {sv_CDS, sv_TE, sv_promoter}:bio1c
#
# Tasks (TASK env or SLURM array): 0 M1p_reml  1 M2p_reml  2 M2p_ml  3-5 M2p_ml_drop_<term>
# Burden rates are rebuilt from results/sv_adaptive/founder_burden_event.csv (the `shared_*_all`
# columns: shared variants, >= 2 carriers, called in >= 90% of founders) and z-scored across the 231
# founders -- verified to reproduce long.csv's split columns at r = 1.000000 before pooling.
# Env: r_env (lme4, lme4qtl). Output: results/sv_adaptive/final_models_pooled/.
suppressMessages({library(lme4); library(lme4qtl)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
# ONESTAGE_DIR / FINAL_OUT / BURDEN_ORIGIN all default to the standard shared-variant run, so existing
# invocations are unchanged. BURDEN_ORIGIN=all pools the no-origin-filter burdens instead, to mirror
# `_sv_burden_final_models.R`'s BURDEN_ORIGIN arm (see sv_burden_origin_sensitivity.ipynb).
IN <- file.path(here, "results", "sv_adaptive", Sys.getenv("ONESTAGE_DIR", "onestage"))
# CRTAG selects a burden table built at a relaxed founder call-rate floor (SV_CALL_MIN in
# _sv_burden_build.py). It only swaps the burden file: fitness, kinship and every covariate are
# unchanged, so the arms are comparable. It enters SUF so the relaxed fits never clobber the reported one.
CRTAG <- Sys.getenv("CRTAG", "")
# BURDEN_MODE: "rate" (default) fits carried/called; "count" fits the raw carried count. The rate divides
# out how many events a founder is genotyped at; the count does not, which is the point of the comparison.
BMODE <- Sys.getenv("BURDEN_MODE", "rate")
stopifnot(BMODE %in% c("rate", "count"))
RAW <- file.path(here, "results", "sv_adaptive", sprintf("founder_burden_event%s.csv", CRTAG))
# BURDEN_FILE: read a differently-classified burden table in the same column convention, e.g.
# founder_burden_event_cargo.csv (`_sv_burden_cargo_export.py`, for POOL_SET=cargo10). Empty by default.
if (nzchar(Sys.getenv("BURDEN_FILE", ""))) RAW <- file.path(here, "results", "sv_adaptive", Sys.getenv("BURDEN_FILE"))
# CRTAG=_minor marks a minor-allele fit: whatever table is read must be a minor-allele build
if (grepl("_minor", CRTAG)) stopifnot(grepl("_minor", basename(RAW)))
OUT <- file.path(here, "results", "sv_adaptive", Sys.getenv("FINAL_OUT", "final_models_pooled"))
ORIGIN <- Sys.getenv("BURDEN_ORIGIN", "shared")
stopifnot(ORIGIN %in% c("shared", "all"))
dir.create(OUT, showWarnings = FALSE)
task <- as.integer(Sys.getenv("TASK", Sys.getenv("SLURM_ARRAY_TASK_ID", "0")))

L <- read.csv(file.path(IN, "long.csv"), colClasses = c(founder = "character"))
K <- as.matrix(read.csv(file.path(IN, "kinship.csv"), row.names = 1, check.names = FALSE))
B <- read.csv(RAW, colClasses = c(founder = "character"))
# Minor-allele fits count the MINOR allele for SNPs too: long.csv's snp_CDS is z(non-Col-0 SNP coding rate) over the
# 231 founders (`_sv_burden_onestage_export.py`), so it is replaced by z(minor-allele SNP coding rate), same scaling,
# from the minor burden table (the cargo tables carry no SNP columns, so founder_burden_event_minor.csv is read).
# The SNP coding burden is ALWAYS on the scale of the SV burdens: count fits z(carried SNPs), rate fits z(carried / called)
# (rule 2026-10-16; until then minor-allele count fits mixed count SV burdens with a SNP proportion). No override.
if (nzchar(Sys.getenv("SNP_SCALE")) && Sys.getenv("SNP_SCALE") != BMODE)
  stop("SNP_SCALE must equal BURDEN_MODE: the SNP and SV burdens are always on the same scale")
SNP_SCALE <- BMODE
if (grepl("_minor", CRTAG) || SNP_SCALE == "count") {
  # minor-allele fits count the minor SNP allele (from the minor table); a count fit on non-Col-0 burdens takes the count
  # from its own table. long.csv's snp_CDS is z(non-Col-0 SNP coding RATE), so it serves only the non-minor rate fits.
  BASE <- if (grepl("_minor", CRTAG)) "founder_burden_event_minor.csv" else "founder_burden_event.csv"
  SB <- if ("called_snp_all_CDS_all" %in% names(B)) B else
    read.csv(file.path(here, "results", "sv_adaptive", BASE), colClasses = c(founder = "character"))
  r <- if (SNP_SCALE == "count") SB$snp_all_CDS_all else SB$snp_all_CDS_all / SB$called_snp_all_CDS_all
  L$snp_CDS <- ((r - mean(r)) / sd(r))[match(L$founder, SB$founder)]
  stopifnot(!anyNA(L$snp_CDS))
  cat(sprintf("snp_CDS: %s SNP coding %s\n", if (grepl("_minor", CRTAG)) "minor-allele" else "non-Col-0", SNP_SCALE))
}

# SUBSET: fit on one sequencing-technology panel only ("cactus" or "shortread"); "" = all 231 founders.
# Burden rates are z-scored WITHIN the subset and pooled_rate_scale.csv is written for that subset, so the
# per-carried-variant conversion stays internally consistent. `cactus` is dropped from the fixed effects
# because it is constant within a panel, and the kinship matrix is subset to the retained founders.
SUBSET <- Sys.getenv("SUBSET", "")
stopifnot(SUBSET %in% c("", "cactus", "shortread"))
if (nzchar(SUBSET)) {
  keep <- B$founder[if (SUBSET == "cactus") B$is_cactus == "True" | B$is_cactus == TRUE
                    else !(B$is_cactus == "True" | B$is_cactus == TRUE)]
  cat(sprintf("SUBSET=%s -> %d founders retained of %d\n", SUBSET, length(keep), nrow(B)))
  stopifnot(length(keep) > 0)
  B <- B[B$founder %in% keep, ]
  L <- L[L$founder %in% keep, ]
  K <- K[as.character(keep), as.character(keep), drop = FALSE]
}

# FOUNDER_DROP: a delete-d jackknife over FOUNDERS. FOUNDER_FRAC names the fraction dropped and
# FOUNDER_SEED the replicate; burdens are z-scored within the retained set, exactly as SUBSET does, so each
# replicate is a self-contained fit on its own founders. This is the founder-level analogue of the
# leave-one-garden-out sweep: the main effects can be jackknifed analytically through the founder-mean
# GLS, but an INTERACTION cannot (every x bio1c term averages to zero there), so testing an interaction
# for dependence on a few founders needs real refits.
FFRAC <- as.numeric(Sys.getenv("FOUNDER_FRAC", "0"))
FSEED <- Sys.getenv("FOUNDER_SEED", "")
if (FFRAC > 0 && nzchar(FSEED)) {
  set.seed(as.integer(FSEED))
  nd <- max(1L, round(FFRAC * nrow(B)))
  drop_f <- sample(B$founder, nd)
  keep2 <- setdiff(B$founder, drop_f)
  cat(sprintf("FOUNDER_DROP seed %s -> dropped %d founders, %d retained\n", FSEED, nd, length(keep2)))
  B <- B[B$founder %in% keep2, ]
  L <- L[L$founder %in% keep2, ]
  K <- K[as.character(keep2), as.character(keep2), drop = FALSE]
}

# TRIM: drop founders from the TAIL of a burden distribution, rather than at random. The random
# jackknife above asks "does any 10% of founders carry this effect"; this asks the sharper question
# "does the TAIL carry it". It matters here because the burdens are right-skewed (skew +1.3 for UTR,
# promoter and intergenic; kurtosis +5.5 for TE), so a handful of very high-load founders sit far from
# everyone else and a linear coefficient gives them large leverage.
#   TRIM_BY    "load" (total carried/total called) or a context name (CDS, UTR, intron, TE, promoter,
#              intergenic) to trim on that context's own rate -- the direct test of whether a term is
#              produced by the tail of its own predictor
#   TRIM_SIDE  hi | lo | both
#   TRIM_PCT   percent trimmed from each named side (default 10)
# Burdens are z-scored within the retained founders, as with SUBSET, so each arm is a self-contained fit.
TRIM_BY <- Sys.getenv("TRIM_BY", "")
if (nzchar(TRIM_BY)) {
  TRIM_SIDE <- Sys.getenv("TRIM_SIDE", "hi")
  TRIM_PCT  <- as.numeric(Sys.getenv("TRIM_PCT", "10"))
  stopifnot(TRIM_SIDE %in% c("hi", "lo", "both"), TRIM_PCT > 0, TRIM_PCT < 50)
  ctx_all <- c("CDS", "UTR", "intron", "TE", "promoter", "intergenic")
  stopifnot(TRIM_BY %in% c("load", ctx_all))
  cc_of <- function(cs) {
    car <- 0; cal <- 0
    for (cc in cs) {
      car <- car + B[[paste0("ins_", ORIGIN, "_", cc, "_all")]] + B[[paste0("del_", ORIGIN, "_", cc, "_all")]]
      cal <- cal + B[[paste0("called_ins_", ORIGIN, "_", cc, "_all")]] +
                   B[[paste0("called_del_", ORIGIN, "_", cc, "_all")]]
    }
    car / cal
  }
  v <- if (TRIM_BY == "load") cc_of(ctx_all) else cc_of(TRIM_BY)
  q <- TRIM_PCT / 100
  keep3 <- rep(TRUE, length(v))
  if (TRIM_SIDE %in% c("hi", "both")) keep3 <- keep3 & v <= quantile(v, 1 - q)
  if (TRIM_SIDE %in% c("lo", "both")) keep3 <- keep3 & v >= quantile(v, q)
  cat(sprintf("TRIM %s %s %.0f%% -> %d founders retained of %d\n", TRIM_BY, TRIM_SIDE, TRIM_PCT,
              sum(keep3), length(keep3)))
  kf <- B$founder[keep3]
  B <- B[B$founder %in% kf, ]
  L <- L[L$founder %in% kf, ]
  K <- K[as.character(kf), as.character(kf), drop = FALSE]
}

# POOL_SET fixes which burden terms exist and which genomic contexts feed each one. Contexts named in no
# group contribute to NO burden -- that is deliberate for sv4 (reference TE) but was an oversight for UTR
# and intron, which are 20% of passing events and entered nothing until `all6` and `cds2` were added.
CTX6 <- c("CDS", "UTR", "intron", "TE", "promoter", "intergenic")
POOL_SET0 <- Sys.getenv("POOL_SET", "sv6")
stopifnot(POOL_SET0 %in% c("sv4", "sv6", "all6", "cds2", "cargo10", "cargo11", "cargo11n", "gcargo16", "gte15", "cargo12s", "cargo12f", "cargo11z", "cargo12z", "size10", "cargo12c", "cargo11c", "cdssz10", "cargo12r", "cargo12t", "cargo14r", "gte18", "cargo12h", "cargo11a"))
# cargo10: content (TE = at least half TE / nTE) x location (CDS, UTR, intron, promoter, intergenic), with the
# reference-TE layer moved from location to content, so a TE inserted into OR deleted from a promoter is one
# class. Needs BURDEN_FILE=founder_burden_event_cargo.csv (`_sv_burden_cargo_build.py` + `_cargo_export.py`).
# LOC6=1 (2026-10-14): every content-family POOL_SET on the SIX locations of burden model 1 (reference TE a location,
# `rte`; burden tables `*_loc6_minor.csv` from `_sv_burden_loc6.py` / `_sv_burden_class_build.py size12`). Every set
# derived from CARGO10 below inherits it; outputs are tagged `_loc6` right after the POOL_SET.
LOC6 <- nzchar(Sys.getenv("LOC6", ""))
LOCV <- if (LOC6) c("cds", "utr", "intron", "rte", "promoter", "intergenic") else c("cds", "utr", "intron", "promoter", "intergenic")
CARGO10 <- c(paste0("TE", LOCV), paste0("nTE", LOCV))
# cargo11: cargo10 with the coding TE class split into LTR retrotransposons (Copia + Gypsy) and every other TE;
# cargo11n: the same with ONSEN (ATCOPIA78) removed from the LTR class -- the family-driver checks.
CARGO11 <- c("TEltrcds", "TEothcds", setdiff(CARGO10, "TEcds"))
CARGO11N <- c("TEltrNoOnsencds", "TEothcds", setdiff(CARGO10, "TEcds"))
# gcargo16: content = what the event carries in GENES and TE (`_sv_gcargo_classes.py`): TE and other (no gene,
# no TE) x the five locations; partial TE, gene (no TE) and gene + TE x genic / nongenic. Needs
# BURDEN_FILE=founder_burden_event_gcargo.csv (`_sv_burden_gcargo_build.py`).
GCARGO16 <- c(paste0("TE", c("cds", "utr", "intron", "promoter", "intergenic")),
              paste0("oth", c("cds", "utr", "intron", "promoter", "intergenic")),
              paste0(c("pTE", "gene", "gTE"), rep(c("genic", "nongenic"), each = 3)))
# gte15: three content groups -- any TE sequence, no gene (TE + partial TE) / carries a gene (gene + gene with TE) /
# other -- each x the five locations. Needs BURDEN_FILE=founder_burden_event_gte15_minor.csv (`_sv_burden_class_build.py gte15`).
GTE15 <- paste0(rep(c("aTE", "gn", "oth"), each = 5), c("cds", "utr", "intron", "promoter", "intergenic"))
# gte18: burden model 3 on the six locations of burden model 1 (reference TE a location, `rte`), as cargo12t is for model 2.
# Needs BURDEN_FILE=founder_burden_event_gte18_minor.csv (`_sv_burden_class_build.py gte18`).
GTE18 <- paste0(rep(c("aTE", "gn", "oth"), each = 6), c("cds", "utr", "intron", "rte", "promoter", "intergenic"))
# cargo12s: cargo10 with each coding class split by SV size, < 500 bp (S) / >= 500 bp (L): is the TE x CDS cost
# content or size? Needs BURDEN_FILE=founder_burden_event_cargo_minor.csv (cargo build + export carry the split).
CARGO12S <- c("TEcdsS", "TEcdsL", "nTEcdsS", "nTEcdsL", setdiff(CARGO10, c("TEcds", "nTEcds")))
# cargo12f: the same with each coding class split by minor-allele count instead, <= 5 (R) / > 5 (C).
CARGO12F <- c("TEcdsR", "TEcdsC", "nTEcdsR", "nTEcdsC", setdiff(CARGO10, c("TEcds", "nTEcds")))
# cargo11z: cargo10 plus a SIZE term, cdssz = the founder's mean log10 length of the coding SVs it carries (minor
# alleles, TE and non-TE together): with content held, does carrying larger coding SVs cost more? Needs
# BURDEN_FILE=founder_burden_event_cargo_minor*.csv with the cdssz columns (cargo build + export).
CARGO11Z <- c(CARGO10, "cdssz")
# cargo12z: the same plus the non-coding counterpart, ncdssz = mean log10 length of the founder's carried non-coding SVs:
# coding SV size against non-coding SV size is the location x size test.
CARGO12Z <- c(CARGO10, "cdssz", "ncdssz")
# size10: the size counterpart of cargo10 -- two size classes, < 500 bp (S) / >= 500 bp (L), content ignored, x the
# five locations. Needs BURDEN_FILE=founder_burden_event_size10_minor.csv (`_sv_burden_class_build.py size10`).
SIZE10 <- paste0(rep(c("S", "L"), each = length(LOCV)), LOCV)
# cargo12c: cargo10 with the two coding terms replaced by CONTINUOUS TE content and size -- per-event effect
# b0 + bT*te + bS*ls + bTS*te*ls, summed over carried coding events: cdsN (count), cdsT (sum te), cdsS (sum centred
# log10 size), cdsTS (sum te*ls). cargo11c drops cdsTS. Needs BURDEN_FILE=founder_burden_event_cont_minor.csv
# (`_sv_burden_class_build.py cont`).
CARGO12C <- c("cdsN", "cdsT", "cdsS", "cdsTS", setdiff(CARGO10, c("TEcds", "nTEcds")))
CARGO11C <- c("cdsN", "cdsT", "cdsS", setdiff(CARGO10, c("TEcds", "nTEcds")))
# cdssz10: cargo10 with the coding split by SIZE instead of content (cdsS < 500 bp, cdsL >= 500 bp; the other eight
# terms unchanged), so it and cargo10 differ only in how coding SVs are split; cargo12s holds both splits.
# Needs BURDEN_FILE=founder_burden_event_cdssz10_minor.csv (`_sv_burden_class_build.py cdssz10`).
CDSSZ10 <- c("cdsS", "cdsL", setdiff(CARGO10, c("TEcds", "nTEcds")))
# cargo12r: cargo10 with each coding class split by READING FRAME -- length a multiple of 3 (I, in-frame) or not (F,
# frameshift). Needs BURDEN_FILE=founder_burden_event_frame_minor.csv (`_sv_burden_class_build.py frame`).
CARGO12R <- c("TEcdsI", "TEcdsF", "nTEcdsI", "nTEcdsF", setdiff(CARGO10, c("TEcds", "nTEcds")))
# cargo14r: as cargo12r with frame defined only where it means a reading-frame change (`_sv_event_classes.py` `frame`:
# the segment inside one coding exon and the event's records agreeing), U = frame undefined (2026-10-10 audit).
# Needs BURDEN_FILE=founder_burden_event_frame3_minor.csv (`_sv_burden_class_build.py frame3`).
CARGO14R <- c("TEcdsI", "TEcdsF", "TEcdsU", "nTEcdsI", "nTEcdsF", "nTEcdsU", setdiff(CARGO10, c("TEcds", "nTEcds")))
# cargo12t: cargo10 with reference TE added as a sixth LOCATION (rte), from the location-only model's cascade, so the two
# models place every event identically (only events inside a reference TE move, out of promoter / intergenic).
# Needs BURDEN_FILE=founder_burden_event_cargo12t_minor.csv (`_sv_burden_class_build.py cargo12t`).
CARGO12T <- paste0(rep(c("TE", "nTE"), each = 6), c("cds", "utr", "intron", "rte", "promoter", "intergenic"))
# cargo12h (2026-10-16, exploratory): cargo10 with each coding class split by whether the event hits a HEAT-responsive gene
# (H; AtGenExpress sustained heat response, `_gene_stress_response.py`) or not (O). cargo11a: the coding TE class split by
# divergence from its family consensus, young (Y, < 2%) / older (A); non-TE coding unsplit. Both use LOC6=1.
CARGO12H <- c("TEcdsH", "TEcdsO", "nTEcdsH", "nTEcdsO", setdiff(CARGO10, c("TEcds", "nTEcds")))
CARGO11A <- c("TEcdsY", "TEcdsA", setdiff(CARGO10, "TEcds"))
GRP <- switch(POOL_SET0,
  cargo10 = setNames(as.list(CARGO10), CARGO10),
  cargo11 = setNames(as.list(CARGO11), CARGO11),
  cargo11n = setNames(as.list(CARGO11N), CARGO11N),
  gcargo16 = setNames(as.list(GCARGO16), GCARGO16),
  gte15 = setNames(as.list(GTE15), GTE15),
  gte18 = setNames(as.list(GTE18), GTE18),
  cargo12s = setNames(as.list(CARGO12S), CARGO12S),
  cargo12f = setNames(as.list(CARGO12F), CARGO12F),
  cargo11z = setNames(as.list(CARGO11Z), CARGO11Z),
  cargo12z = setNames(as.list(CARGO12Z), CARGO12Z),
  size10 = setNames(as.list(SIZE10), SIZE10),
  cargo12c = setNames(as.list(CARGO12C), CARGO12C),
  cargo11c = setNames(as.list(CARGO11C), CARGO11C),
  cdssz10 = setNames(as.list(CDSSZ10), CDSSZ10),
  cargo12r = setNames(as.list(CARGO12R), CARGO12R),
  cargo14r = setNames(as.list(CARGO14R), CARGO14R),
  cargo12t = setNames(as.list(CARGO12T), CARGO12T),
  cargo12h = setNames(as.list(CARGO12H), CARGO12H),
  cargo11a = setNames(as.list(CARGO11A), CARGO11A),
  sv4  = list(CDS = "CDS", promoter = "promoter", intergenic = "intergenic"),
  sv6  = list(CDS = "CDS", TE = "TE", promoter = "promoter", intergenic = "intergenic"),
  all6 = list(CDS = "CDS", UTR = "UTR", intron = "intron", TE = "TE",
              promoter = "promoter", intergenic = "intergenic"),
  cds2 = list(CDS = "CDS", nonCDS = c("UTR", "intron", "TE", "promoter", "intergenic")))
CTX <- names(GRP)
z <- function(v) (v - mean(v)) / sd(v)
P <- data.frame(founder = B$founder)
cnt <- list()
# BURDEN_STRATIFY=freq: split the contexts named in STRATIFY_CTX into ALT-frequency bins (FREQ_BINS),
# reading the dedicated table from `_sv_burden_freq_bins.py`. Contexts not named stay pooled over all
# frequencies, so the model stays as close as possible to the unstratified one. Empty by default.
# NOTE the frequency table has no origin classes: it is `all` variants only, matching BURDEN_ORIGIN=all.
# NOTE `private` (MAC 1) is only interpretable within the cactus panel -- see the header of
# _sv_burden_freq_bins.py. Fitting it on all 231 founders measures assembly route, not biology.
STRATIFY <- Sys.getenv("BURDEN_STRATIFY", "")
stopifnot(STRATIFY %in% c("", "freq", "size", "callrate", "tierdens", "tiersize"))
DEFBINS <- if (identical(STRATIFY, "size")) "small,medium,large" else "rare,common"
FBINS <- setdiff(strsplit(Sys.getenv("FREQ_BINS", DEFBINS), "[,: ]+")[[1]], "")
SCTX  <- setdiff(strsplit(Sys.getenv("STRATIFY_CTX", "CDS"), "[,: ]+")[[1]], "")
if (nzchar(STRATIFY)) {
  stopifnot(ORIGIN == "all", all(SCTX %in% CTX), POOL_SET0 %in% c("sv4", "sv6", "all6", "cds2"))
  FR <- read.csv(file.path(here, "results", "sv_adaptive",
                           sprintf("founder_burden_event_%s%s%s.csv", STRATIFY,
                                   if (grepl("_minor", CRTAG)) "_minor" else "",     # minor-allele strata with minor burdens
                                   Sys.getenv("STRATA_TAG", ""))),                   # an alternative binning (e.g. _2bin)
                 colClasses = c(founder = "character"))
  FR <- FR[match(B$founder, FR$founder), ]
  stopifnot(identical(FR$founder, B$founder))
  cat(sprintf("BURDEN_STRATIFY=%s: contexts %s split into bins %s\n", STRATIFY,
              paste(SCTX, collapse = "+"), paste(FBINS, collapse = "+")))
}
for (ctx in CTX) {
  if (nzchar(STRATIFY) && ctx %in% SCTX) {
    for (fb in FBINS) {
      carried <- FR[[paste0("ins_", ctx, "_", fb)]] + FR[[paste0("del_", ctx, "_", fb)]]
      called  <- FR[[paste0("called_ins_", ctx, "_", fb)]] + FR[[paste0("called_del_", ctx, "_", fb)]]
      stopifnot(all(called > 0))
      rate <- carried / called
      v <- if (BMODE == "count") carried else rate
      P[[paste0("sv_", ctx, "_", fb)]] <- z(v)
      cnt[[paste0(ctx, "_", fb)]] <- c(sd_rate = if (BMODE == "count") sd(v) / median(called) else sd(rate),
                                       med_called = median(called), med_carried = median(carried))
    }
    next
  }
  carried <- 0; called <- 0
  for (cc in GRP[[ctx]]) {                       # a group may pool several contexts (e.g. cds2's nonCDS)
    carried <- carried + B[[paste0("ins_", ORIGIN, "_", cc, "_all")]] + B[[paste0("del_", ORIGIN, "_", cc, "_all")]]
    called  <- called  + B[[paste0("called_ins_", ORIGIN, "_", cc, "_all")]] +
                         B[[paste0("called_del_", ORIGIN, "_", cc, "_all")]]
  }
  rate <- carried / called
  # cdssz / ncdssz are MEAN log10 lengths (sum over carried events / number carried), not burdens: they stay the mean
  # in count mode too -- their sum would just be another count
  v <- if (BMODE == "count" && !(ctx %in% c("cdssz", "ncdssz"))) carried else rate
  P[[paste0("sv_", ctx)]] <- z(v)
  # kept for the per-variant conversion: with counts, sd(count)/med_called reproduces the same
  # "per one carried event" scale that sd(rate) gives in rate mode, so the two are directly comparable
  cnt[[ctx]] <- c(sd_rate = if (BMODE == "count" && !(ctx %in% c("cdssz", "ncdssz"))) sd(v) / median(called) else sd(rate),
                  med_called = median(called), med_carried = median(carried))
}
# PARAM: refit in a LOAD + PLACEMENT basis instead of six per-context burdens. The six context rates
# correlate 0.83-0.97, so "sv_CDS holding the other five fixed" is a narrow contrast and the six
# coefficients are hard to read separately. Two parameterisations are offered, both estimated DIRECTLY --
# the terms below are the model's own fixed effects, so they get their own SEs, their own random garden
# slopes and their own temperature interactions, rather than being recovered post hoc from a contrast.
#
#   PARAM=basis  exact change of basis. sv_load is the all-six-up-together direction and sv_enr_<ctx> is
#                "context up, the others down to hold the total fixed". The fitted coefficients equal the
#                linear contrasts of the six-burden fit exactly (same likelihood, same fit, rotated axes),
#                so this arm also serves as the check that the post-hoc contrasts were computed right.
#   PARAM=share  a genuinely different model, not a rotation: sv_load is the pooled rate (total carried
#                / total called; the total carried count under BURDEN_MODE=count) and sv_enr_<ctx> is built from the SHARE of a founder's carried events
#                that sit in that context. This is the biological question stated directly -- two
#                founders carrying the same number of SVs, do they differ by where those SVs sit?
#
# Six shares sum to one and six enrichment contrasts sum to zero, so only five are ever independent --
# a property of proportions, not a modelling choice. Spending that redundancy on a dropped REFERENCE
# context was tried and removed: it makes every coefficient read "instead of in CDS" or "instead of in
# intergenic", the whole picture changes with the choice of yardstick, and the resulting ranking is partly
# an artefact of it. `share` spends the redundancy on a symmetric constraint instead: the shares enter as
# differences from one column, which makes the fitted coefficients the SUM-TO-ZERO deviations -- each is
# that context's share effect relative to the AVERAGE of the six, and the six sum to zero. The coding
# column cancels, so any PARAM_DROP gives the same coefficients; it is only a device for making the sixth
# a fitted term rather than minus the sum of the other five.
PARAM <- Sys.getenv("PARAM", "")
PDROP <- Sys.getenv("PARAM_DROP", "intergenic")
stopifnot(PARAM %in% c("", "basis", "share"))
if (nzchar(PARAM)) {
  stopifnot(POOL_SET0 == "all6", !nzchar(STRATIFY), PDROP %in% CTX)
  KEEP <- setdiff(CTX, PDROP)
  tot_carried <- 0; tot_called <- 0
  for (cc in CTX) {
    tot_carried <- tot_carried + B[[paste0("ins_", ORIGIN, "_", cc, "_all")]] +
                                 B[[paste0("del_", ORIGIN, "_", cc, "_all")]]
    tot_called  <- tot_called  + B[[paste0("called_ins_", ORIGIN, "_", cc, "_all")]] +
                                 B[[paste0("called_del_", ORIGIN, "_", cc, "_all")]]
  }
  if (PARAM == "share") {
    # count mode: the load is the total carried count; the shares are already counts over counts, so they are the
    # same in both modes and only the load term differs
    P[["sv_load"]] <- z(if (BMODE == "count") tot_carried else tot_carried / tot_called)
    SH <- sapply(CTX, function(cc)
      z((B[[paste0("ins_", ORIGIN, "_", cc, "_all")]] +
         B[[paste0("del_", ORIGIN, "_", cc, "_all")]]) / tot_carried))
    # the share minus the dropped column: sum-to-zero coding, so the fitted coefficient is that
    # context's effect relative to the average context and is invariant to which column is subtracted
    for (cc in KEEP) P[[paste0("sv_enr_", cc)]] <- SH[, cc] - SH[, PDROP]
  } else {
    # rows of A are the contrasts we want coefficients FOR; u = z %*% solve(A) makes them the fitted terms
    A <- rbind(rep(1, length(CTX)),
               t(sapply(KEEP, function(cc) ifelse(CTX == cc, 1, -1 / (length(CTX) - 1)))))
    Zm <- as.matrix(P[, paste0("sv_", CTX)])
    U  <- Zm %*% solve(A)
    colnames(U) <- c("sv_load", paste0("sv_enr_", KEEP))
    for (nm in colnames(U)) P[[nm]] <- as.numeric(U[, nm])
  }
  CTX <- c("load", paste0("enr_", KEEP))
  cat(sprintf("PARAM = %s (dropping %s) -> terms: %s\n", PARAM, PDROP,
              paste(paste0("sv_", CTX), collapse = ", ")))
}
# The per-variant scale must be tagged with everything that changes what the burdens ARE: a stratified run
# redefines the contexts (sv_CDS -> sv_CDS_rare etc.), so sharing one filename let each arm silently clobber
# the previous arm's scale. RE_DROP is excluded on purpose -- it changes only the random effects.
EXFIX <- Sys.getenv("EXTRA_FIXED", "")
SCALESUF <- paste0(if (nzchar(EXFIX)) paste0("_x_", gsub("[^A-Za-z0-9]+", "", EXFIX)) else "",
                   if (!(POOL_SET0 %in% c("sv4", "sv6"))) paste0("_", POOL_SET0) else "",
                   if (LOC6) "_loc6" else "",
                   if (nzchar(SUBSET)) paste0("_", SUBSET) else "",
                   if (nzchar(STRATIFY)) paste0("_freq", gsub("[^A-Za-z0-9]+", "",
                                                paste(c(SCTX, FBINS), collapse = ""))) else "",
              if (FFRAC > 0 && nzchar(FSEED)) paste0("_jk", round(100*FFRAC), "s", FSEED) else "",
              if (nzchar(TRIM_BY)) paste0("_trim", gsub("[^A-Za-z0-9]+", "", TRIM_BY), Sys.getenv("TRIM_SIDE", "hi"), Sys.getenv("TRIM_PCT", "10")) else "",
              if (BMODE == "count") "_count" else "",
                   if (nzchar(PARAM)) paste0("_", PARAM, gsub("[^A-Za-z0-9]+", "", PDROP)) else "",
              CRTAG)
write.csv(do.call(rbind, lapply(names(cnt), function(x) data.frame(context = x, t(cnt[[x]])))),
          file.path(OUT, paste0("pooled_rate_scale", SCALESUF, ".csv")), row.names = FALSE)

# founder ORIGIN climate (B$bio1 is the accession's home bio1; L$bio1 is the GARDEN's) -- carried so that
# EXTRA_FIXED can add an origin x garden-climate term, the local-adaptation control.
P$obio1 <- B$bio1
# founder genotyping quality, so EXTRA_FIXED can add `callrate_sv`: within the cactus panel the rare-bin
# burden tracks it (r = -0.44, p = 4e-05) while private and common do not, so a stratified fit should control it
P$callrate_sv <- B$callrate_sv
L <- merge(L, P, by = "founder")
stopifnot(nrow(L) == length(unique(L$founder)) * length(unique(L$garden)))
cat(sprintf("fitting on %d founders x %d gardens = %d rows\n", length(unique(L$founder)), length(unique(L$garden)), nrow(L)))
L$kin <- L$founder; L$fid <- factor(L$founder); L$garden <- factor(L$garden)
b1 <- unique(L[, c("garden", "bio1")])
# PERM_SEED: shuffle which temperature belongs to which GARDEN, then refit. This is the null for every
# burden x bio1c term: founders keep their burdens and their kinship, gardens keep their own mean fitness
# and their own random effects, and the ONLY thing destroyed is the pairing between a garden's identity
# and its temperature. obio1c:bio1c is nulled by the same shuffle, so the burden interactions are tested
# against a null in which no term may track real garden temperature.
PERM_SEED <- Sys.getenv("PERM_SEED", "")
if (nzchar(PERM_SEED)) {
  set.seed(as.integer(PERM_SEED))
  b1$bio1 <- b1$bio1[sample.int(nrow(b1))]
  L$bio1 <- b1$bio1[match(L$garden, b1$garden)]
  cat(sprintf("PERMUTED garden temperature, seed %s\n", PERM_SEED))
}
# GARDEN_DROP: refit without one or more gardens (colon- or comma-separated garden ids). The design is
# balanced -- all 231 founders in all 31 gardens -- so dropping a garden removes 231 rows and nothing else.
# The motivating question is whether a burden effect is carried by a handful of gardens: the hot sites
# where selection was strong enough that survival itself is climate-filtered are the obvious suspects, and
# a leave-one-garden-out sweep says directly how much any single garden is worth. Garden temperature is
# re-centred on the gardens that remain, so bio1c keeps meaning "relative to the gardens being fitted".
GDROP <- setdiff(strsplit(Sys.getenv("GARDEN_DROP", ""), "[,:+ ]+")[[1]], "")
if (length(GDROP)) {
  stopifnot(all(GDROP %in% as.character(b1$garden)))
  L  <- L[!(as.character(L$garden) %in% GDROP), ]
  b1 <- b1[!(as.character(b1$garden) %in% GDROP), ]
  cat(sprintf("GARDEN_DROP = %s -> %d gardens, %d rows\n", paste(GDROP, collapse = ","),
              nrow(b1), nrow(L)))
}
L$bio1c <- L$bio1 - mean(b1$bio1); b1$bio1c <- b1$bio1 - mean(b1$bio1)

# POOL_SET: sv6 (default) keeps the reference-TE context term; sv4 drops it entirely, so TE-context
# variants contribute to NO burden -- the pooled analogue of _sv_burden_final_models.R's SV_SET=sv4 arm.
POOL_SET <- POOL_SET0
L$obio1c <- L$obio1 - mean(unique(L[, c("founder", "obio1")])$obio1)
# expand any stratified context into its per-bin terms, keeping the original ordering
expand <- function(v) unlist(lapply(v, function(t) {
  ctx <- sub("^sv_", "", t)
  if (nzchar(STRATIFY) && ctx %in% SCTX) paste0("sv_", ctx, "_", FBINS) else t
}))
# which burdens get a garden-temperature interaction and a random garden slope
SV3 <- expand(switch(POOL_SET,
  cargo10 = paste0("sv_", CARGO10),
  cargo11 = paste0("sv_", CARGO11),
  cargo11n = paste0("sv_", CARGO11N),
  gcargo16 = paste0("sv_", GCARGO16),
  gte15 = paste0("sv_", GTE15),
  gte18 = paste0("sv_", GTE18),
  cargo12s = paste0("sv_", CARGO12S),
  cargo12f = paste0("sv_", CARGO12F),
  cargo11z = paste0("sv_", CARGO11Z),
  cargo12z = paste0("sv_", CARGO12Z),
  size10 = paste0("sv_", SIZE10),
  cargo12c = paste0("sv_", CARGO12C),
  cargo11c = paste0("sv_", CARGO11C),
  cdssz10 = paste0("sv_", CDSSZ10),
  cargo12r = paste0("sv_", CARGO12R),
  cargo14r = paste0("sv_", CARGO14R),
  cargo12h = paste0("sv_", CARGO12H),
  cargo11a = paste0("sv_", CARGO11A),
  sv4  = c("sv_CDS", "sv_promoter"),
  sv6  = c("sv_CDS", "sv_TE", "sv_promoter"),
  all6 = c("sv_CDS", "sv_TE", "sv_promoter"),
  cds2 = c("sv_CDS", "sv_nonCDS")))
# INTER_SET overrides which burdens get an interaction + random garden slope, e.g. "all" to give every
# modelled context one. It enters SUF so these fits never overwrite the default parameterisation.
INTER_SET <- Sys.getenv("INTER_SET", "")
if (nzchar(INTER_SET)) {
  SV3 <- if (INTER_SET == "all") expand(paste0("sv_", CTX)) else expand(strsplit(INTER_SET, "[,:]")[[1]])
  stopifnot(all(SV3 %in% expand(paste0("sv_", CTX))))
}
ALLB <- expand(paste0("sv_", CTX))
fixed <- paste(c("snp_CDS", ALLB, "cactus"), collapse = " + ")
# `cactus` is constant within a technology panel -> unidentifiable, drop it
if (nzchar(SUBSET)) fixed <- sub(" \\+ cactus", "", fixed)
# RE_DROP: optional comma/colon-separated random-effect components to prune -- "fid" drops the independent
# founder intercept, an SV3 name drops that term's random garden slope. Needed for the single-technology
# panels, where some slope variances sit at the boundary (isSingular): a slope pinned at zero still costs a
# parameter and leaves that term's interaction SE anti-conservative, so the honest fix is to remove it.
# Empty by default, so every existing invocation is unchanged. Applied identically to the base and the
# drop-one-interaction refits, so the LRTs stay like-for-like.
# split on comma, colon, plus or space: sbatch --export treats commas as its own separator, so a
# multi-component RE_DROP must be passed colon-separated ("fid:sv_CDS").
RE_DROP <- setdiff(strsplit(Sys.getenv("RE_DROP", ""), "[,:+ ]+")[[1]], "")
stopifnot(all(RE_DROP %in% c("fid", SV3)))
RE_SV <- setdiff(SV3, RE_DROP)
re <- paste(c("(1 | garden)", "(1 | kin)", if (!("fid" %in% RE_DROP)) "(1 | fid)",
              sprintf("(0 + %s | garden)", RE_SV)), collapse = " + ")
# EXTRA_RE: append arbitrary random-effect terms. The motivating case is "(0 + obio1c | garden)", which
# lets LOCAL ADAPTATION have its own strength in every garden instead of being forced to scale linearly
# with garden temperature through the single obio1c:bio1c coefficient. Per-garden local-adaptation slopes
# correlate with garden temperature at only r = 0.39, so the linear term leaves most of that heterogeneity
# in the residual -- where a burden x temperature interaction can pick it up. Empty by default.
EXTRA_RE <- Sys.getenv("EXTRA_RE", "")
if (nzchar(EXTRA_RE)) re <- paste(re, EXTRA_RE, sep = " + ")
if (length(RE_DROP)) cat(sprintf("RE_DROP = %s  -> random effects: %s\n", paste(RE_DROP, collapse = ","), re))
# EXTRA_FIXED: optional extra fixed terms, e.g. "obio1c + obio1c:bio1c" to control founder origin climate
# and its interaction with garden climate (the local-adaptation confound). Empty by default.
EXTRA <- Sys.getenv("EXTRA_FIXED", "")
form <- function(inter) as.formula(paste("y ~", paste(c(fixed, if (length(inter)) sprintf("%s:bio1c", inter),
                                                        if (nzchar(EXTRA)) EXTRA),
                                                      collapse = " + "), "+", re))

SUF <- paste0(if (nzchar(EXTRA)) paste0("_x_", gsub("[^A-Za-z0-9]+", "", EXTRA)) else "",
              if (nzchar(EXTRA_RE)) paste0("_re", gsub("[^A-Za-z0-9]+", "", EXTRA_RE)) else "",
              if (!(POOL_SET %in% c("sv4", "sv6"))) paste0("_", POOL_SET) else "",
              if (LOC6) "_loc6" else "",
              if (nzchar(SUBSET)) paste0("_", SUBSET) else "",
              if (length(RE_DROP)) paste0("_re", gsub("[^A-Za-z0-9]+", "", paste(RE_DROP, collapse = ""))) else "",
              if (nzchar(STRATIFY)) paste0("_freq", gsub("[^A-Za-z0-9]+", "", paste(c(SCTX, FBINS), collapse = ""))) else "",
              if (nzchar(PARAM)) paste0("_", PARAM, gsub("[^A-Za-z0-9]+", "", PDROP)) else "",
              if (length(GDROP)) paste0("_g", gsub("[^A-Za-z0-9]+", "", paste(GDROP, collapse = ""))) else "",
              if (FFRAC > 0 && nzchar(FSEED)) paste0("_jk", round(100*FFRAC), "s", FSEED) else "",
              if (nzchar(TRIM_BY)) paste0("_trim", gsub("[^A-Za-z0-9]+", "", TRIM_BY), Sys.getenv("TRIM_SIDE", "hi"), Sys.getenv("TRIM_PCT", "10")) else "",
              if (BMODE == "count") "_count" else "",
              if (nzchar(INTER_SET)) paste0("_int", gsub("[^A-Za-z0-9]+", "", INTER_SET)) else "",
              CRTAG)

TASKS <- list(list(name = "M1p_reml", inter = character(0), REML = TRUE),
              list(name = "M2p_reml", inter = SV3, REML = TRUE),
              list(name = "M2p_ml", inter = SV3, REML = FALSE))
for (t in SV3) TASKS[[length(TASKS) + 1]] <- list(name = paste0("M2p_ml_drop_", t), inter = setdiff(SV3, t), REML = FALSE)
T <- TASKS[[task + 1]]
cat(sprintf("task %d: %s  (REML = %s)  origin = %s  set = %s  out = %s\nformula: %s\n",
            task, T$name, T$REML, ORIGIN, POOL_SET, OUT, deparse1(form(T$inter))))

t0 <- Sys.time()
m <- relmatLmer(form(T$inter), data = L, relmat = list(kin = K), REML = T$REML)
cat(sprintf("fitted in %.1f s  singular = %s\n", as.numeric(difftime(Sys.time(), t0, units = "secs")), isSingular(m)))

s <- summary(m)$coefficients
# A permuted fit must never touch the reported model's files: write only to perm/ and stop here.
if (nzchar(PERM_SEED)) {
  PO <- file.path(OUT, "perm"); dir.create(PO, showWarnings = FALSE)
  write.csv(data.frame(seed = as.integer(PERM_SEED), term = rownames(s), estimate = s[, 1],
                       se = s[, 2], z = s[, 3]),
            file.path(PO, sprintf("perm_%s%s_%s.csv", T$name, SUF, PERM_SEED)), row.names = FALSE)
  cat("done (permutation)\n"); quit(save = "no")
}
write.csv(data.frame(term = rownames(s), estimate = s[, 1], se = s[, 2], z = s[, 3], p = 2 * pnorm(-abs(s[, 3]))),
          file.path(OUT, sprintf("coef_%s%s.csv", T$name, SUF)), row.names = FALSE)
vc <- as.data.frame(VarCorr(m))
write.csv(vc[, c("grp", "var1", "vcov")], file.path(OUT, sprintf("varcomp_%s%s.csv", T$name, SUF)), row.names = FALSE)
ll <- logLik(m)
write.csv(data.frame(model = paste0(T$name, SUF), REML = T$REML, logLik = as.numeric(ll), df = attr(ll, "df"),
                     singular = isSingular(m)), file.path(OUT, sprintf("loglik_%s%s.csv", T$name, SUF)), row.names = FALSE)

# --- self-documenting specification row -------------------------------------------------------------
# Every fit records what it was, so the model registry can never drift from the fits it describes.
# `_collect_model_registry.py` prefers these files and falls back to decoding the filename for older runs.
spec <- data.frame(
  model_id  = paste0(basename(OUT), "/", T$name, SUF),
  model     = T$name, suffix = SUF, estimator = if (T$REML) "REML" else "ML",
  formula   = deparse1(form(T$inter)),
  fixed     = fixed, random = re,
  unit = "pooled", origin = ORIGIN, te_term = POOL_SET,
  subset = if (nzchar(SUBSET)) SUBSET else "all_founders",
  extra_fixed = EXTRA, re_drop = paste(RE_DROP, collapse = ","),
  stratify = STRATIFY, stratify_ctx = paste(SCTX, collapse = ","),
  freq_bins = if (nzchar(STRATIFY)) paste(FBINS, collapse = ",") else "",
  onestage_dir = basename(IN),
  n_founders = length(unique(L$founder)), n_gardens = length(unique(L$garden)), n_rows = nrow(L),
  logLik = as.numeric(ll), df = attr(ll, "df"), singular = isSingular(m),
  fitted_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  git_commit = tryCatch(system("git rev-parse --short HEAD", intern = TRUE, ignore.stderr = TRUE)[1],
                        error = function(e) NA_character_),
  stringsAsFactors = FALSE)
write.csv(spec, file.path(OUT, sprintf("spec_%s%s.csv", T$name, SUF)), row.names = FALSE)
if (T$REML) {
  write.csv(as.matrix(vcov(m)), file.path(OUT, sprintf("vcov_%s%s.csv", T$name, SUF)))
  # per-garden total effect of each pooled SV term (fixed part + random slope), as in _sv_burden_final_models.R
  fe <- fixef(m); rg <- ranef(m, condVar = TRUE)$garden; pv <- attr(rg, "postVar"); out <- NULL
  # every random garden slope, not just the SV ones: EXTRA_RE can add others (e.g. obio1c), and their
  # per-garden values are exactly what a "how strong is local adaptation in this garden" figure needs
  for (t in setdiff(names(rg), "(Intercept)")) {
    k <- match(t, names(rg)); sdv <- rep(NA_real_, nrow(rg))
    if (is.list(pv) && length(pv) >= k) sdv <- sqrt(pv[[k]][1, 1, ]) else if (is.array(pv)) sdv <- sqrt(pv[k, k, ])
    x <- b1$bio1c[match(rownames(rg), b1$garden)]
    # lme4 may name the interaction either way round depending on model-frame order
    inm <- intersect(c(paste0(t, ":bio1c"), paste0("bio1c:", t)), names(fe))
    fixed_part <- fe[t] + (if (length(inm)) fe[inm[1]] * x else 0)
    out <- rbind(out, data.frame(term = t, garden = rownames(rg), bio1 = b1$bio1[match(rownames(rg), b1$garden)],
                                 fixed_part = fixed_part, slope_blup = rg[[t]], cond_sd = sdv, total = fixed_part + rg[[t]]))
  }
  write.csv(out, file.path(OUT, sprintf("garden_%s%s.csv", T$name, SUF)), row.names = FALSE)
  # per-observation partial residuals, so a per-garden "fitness against burden" figure can be drawn from
  # THIS fit instead of from raw per-garden regressions. The component-plus-residual for term t is
  #   resid + (that garden's TOTAL slope for t) * x_t
  # which has every other covariate -- kinship, the SNP burden, assembly route, origin climate, local
  # adaptation, the other burdens -- already removed, and whose within-garden slope is exactly the
  # model's conditional effect in that garden.
  rs <- data.frame(founder = as.character(L$founder), garden = as.character(L$garden),
                   y = L$y, fitted = fitted(m), resid = residuals(m))
  for (t in setdiff(names(rg), "(Intercept)")) if (t %in% names(L)) rs[[t]] <- L[[t]]
  write.csv(rs, file.path(OUT, sprintf("resid_%s%s.csv", T$name, SUF)), row.names = FALSE)
}
cat("done\n")
