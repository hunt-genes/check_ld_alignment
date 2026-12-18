## ---------------------------------------------------------------------------
## generalised_ivw_loop.R   (v2.2)
##
## Aris's generalised IVW loop, with the alignment step replaced and the
## palindromic frequency check folded in. Same shape as before: one pass per
## target, results accumulated into dfGenIVW.
##
## What changed and why is in the comments at each step. The short version:
## the previous sanitising block handled two allele configurations out of
## eight, and the two it gets wrong for palindromic SNPs fail silently.
##
##   source("check_ld_alignment.R")
##   source("align_rho.R")
##   source("generalised_ivw_loop.R")
## ---------------------------------------------------------------------------

library(dplyr)
library(data.table)

if (!exists("align_rho")) stop("source('check_ld_alignment.R') and align_rho.R first")


## ===========================================================================
## Once, before the loop
## ===========================================================================

plink_bin <- genetics.binaRies::get_plink_binary()
bfile     <- 'D:/Users/Admin/Documents/ISM_NTNU/RScript/reference-pop/EUR'

## Panel allele frequencies, needed to resolve palindromic SNPs. Built once
## from the same reference panel the LD matrix comes from; skipped if already
## there. --keep-allele-order matters here too: it makes MAF the frequency of
## the .bim A1, which is the allele the LD matrix is anchored to.
frq_stem <- file.path(dirname(bfile), paste0(basename(bfile), "_freq"))
if (!file.exists(paste0(frq_stem, ".frq"))) {
  message("Building allele frequencies (once): ", frq_stem, ".frq")
  system2(plink_bin, c("--bfile", shQuote(bfile),
                       "--freq", "--keep-allele-order",
                       "--out",  shQuote(frq_stem)))
}
frq <- read_plink_frq(paste0(frq_stem, ".frq"))


## ===========================================================================
## The loop
## ===========================================================================

dfGenIVW   <- data.table()
dfAlignLog <- data.table()      # one row per target: what alignment did

for (i in seq_along(keyExpName$id.exposure)) {

  target <- keyExpName$id.exposure[i]
  message("\n==== ", target, " ====")

  df <- dat %>% dplyr::filter(id.exposure == target)

  ## --- LD matrix ----------------------------------------------------------
  ## with_alleles = TRUE is the default, but state it: everything downstream
  ## depends on the alleles being in the dimnames.
  calc.rho <- ieugwasr::ld_matrix_local(
    variants     = unlist(df$SNP),
    bfile        = bfile,
    plink_bin    = plink_bin,
    with_alleles = TRUE
  )

  ## Variants PLINK could not find are absent from the matrix. Record it;
  ## the supplement's SNP counts need to match what was actually used.
  n_missing <- length(setdiff(df$SNP, parse_ld_names(rownames(calc.rho))$SNP))
  if (n_missing > 0)
    message("  ", n_missing, " variant(s) absent from the reference panel")

  ## --- alignment ----------------------------------------------------------
  ## Replaces the whole previous "Sanitizing matrix and match data frame"
  ## block. align_rho() does three things that block did not:
  ##
  ##   * matches alleles on all eight configurations, not just exact match and
  ##     exact swap, so a SNP reported on the opposite strand is handled
  ##     instead of falling through to +1
  ##   * resolves palindromic SNPs (A/T, C/G) by comparing the panel A1
  ##     frequency with eaf.exposure, rather than trusting labels that read
  ##     the same on either strand
  ##   * returns df and rho already in the same order, so no separate
  ##     match() step and no chance of an NA row
  ##
  ## It does NOT rename the matrix dimnames. The panel's own allele labels are
  ## kept, so the alignment can still be audited afterwards.
  a <- align_rho(df, calc.rho, frq = frq, verbose = TRUE)

  ## --- assertions ---------------------------------------------------------
  ## Cheap, and they turn a silent wrong answer into a stop().
  stopifnot(identical(as.character(a$df$SNP), rownames(a$rho)))
  stopifnot(nrow(a$df) == nrow(a$rho), nrow(a$df) >= 2)
  stopifnot(!anyNA(a$df$beta.exposure), !anyNA(a$df$beta.outcome),
            !anyNA(a$df$se.exposure),   !anyNA(a$df$se.outcome))
  stopifnot(!anyNA(a$rho))
  stopifnot(isTRUE(all.equal(a$rho, t(a$rho), check.attributes = FALSE)))

  ## --- MR -----------------------------------------------------------------
  ## correlation = (not corr =). The old code worked only because R matched
  ## the abbreviation; it would break if another argument starting "corr"
  ## were ever added. correl is set automatically when a correlation matrix
  ## is supplied, so it is not passed here.
  MRInputObject.cor <- MendelianRandomization::mr_input(
    bx          = a$df$beta.exposure,
    bxse        = a$df$se.exposure,
    by          = a$df$beta.outcome,
    byse        = a$df$se.outcome,
    correlation = a$rho
  )

  IVWObject.correl <- MendelianRandomization::mr_ivw(
    MRInputObject.cor,
    model        = "random",     # explicit: "default" is fixed effects at <4 SNPs
    distribution = "normal",
    alpha        = 0.05
  )

  ## --- sanity check on the standard error ---------------------------------
  ## Accounting for positive LD should widen the interval. mr_ivw floors the
  ## residual standard error at 1, so it cannot shrink the SE through
  ## under-dispersion: if the generalised SE still comes out below the
  ## independent one while the mean correlation is positive, the matrix is
  ## the only thing left to blame.
  ind <- ind_ivw(a$df$beta.exposure, a$df$beta.outcome, a$df$se.outcome)
  off <- a$rho[upper.tri(a$rho)]
  if (IVWObject.correl$StdError < ind["se"] && mean(off) > 0)
    warning(target, ": generalised SE (", signif(IVWObject.correl$StdError, 3),
            ") is below independent IVW SE (", signif(ind["se"], 3),
            ") with mean r = ", signif(mean(off), 3), ". Check the matrix.")

  ## --- collect ------------------------------------------------------------
  dfGenIVW <- rbind(dfGenIVW, data.table(
    id.exposure = unique(a$df$id.exposure),
    id.outcome  = unique(a$df$id.outcome),
    outcome     = unique(a$df$outcome),
    exposure    = unique(a$df$exposure),
    method      = 'Generalized IVW',
    nsnp        = IVWObject.correl$SNPs,
    b           = IVWObject.correl$Estimate,
    se          = IVWObject.correl$StdError,
    pval        = IVWObject.correl$Pvalue,
    rse         = IVWObject.correl$RSE,
    IntermediatePheno = unique(a$df$IntermediatePheno)
  ))

  ## Per-target record for the supplement: how many SNPs went in, how many
  ## were flipped, how many dropped and which.
  dfAlignLog <- rbind(dfAlignLog, data.table(
    id.exposure   = target,
    n_requested   = length(unique(df$SNP)),
    n_in_panel    = length(rownames(calc.rho)),
    n_used        = nrow(a$df),
    n_flipped     = sum(a$sign == -1),
    n_dropped     = length(a$dropped),
    dropped_snps  = paste(a$dropped, collapse = ";"),
    se_ind_ivw    = unname(ind["se"]),
    mean_r        = mean(off)
  ))
}

print(dfAlignLog)
