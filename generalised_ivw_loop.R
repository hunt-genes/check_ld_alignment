## ---------------------------------------------------------------------------
## generalised_ivw_loop.R   (v2.3)
##
## Generalised IVW loop with alignment and the palindromic frequency check.
##
## v2.3 fixes two bugs in v2.2, both found by running it:
##
##   1. MISLABELLED ROWS. The collect block read id.exposure, outcome,
##      exposure and IntermediatePheno from a$df. When a target had a single
##      SNP and the alignment call was skipped, `a` still held the PREVIOUS
##      target's data, so those rows were written out under the previous
##      target's name with the current target's estimates. In the first run
##      ACEI appeared as SBP_BB, and MG3 and GDF15 both appeared as
##      HbA1c_SGLT2I. The labels now come from `target` and `df`, which are
##      never stale, and single-SNP targets no longer need a separate branch.
##
##   2. SINGLE-SNP TARGETS ERRORED. align_rho() dropped an unresolvable
##      palindromic SNP and then found nothing left. For one variant the
##      matrix is [1] and flipping gives (-1)(-1)*1 = 1, so alignment cannot
##      change anything: align_rho() and check_alignment() now return early
##      instead of failing, and the estimate is the Wald ratio as it should be.
##
## Also: the "TRUE" allele repair is applied to every matrix, not only 1x1
## ones, and is handled inside parse_ld_names() as well. See fix_allele_names().
##
##   source("check_ld_alignment.R")
##   source("align_rho.R")
## ---------------------------------------------------------------------------

library(dplyr)
library(data.table)

if (!exists("align_rho")) stop("source('check_ld_alignment.R') and align_rho.R first")


## ===========================================================================
## Once, before the loop
## ===========================================================================

plink_bin <- genetics.binaRies::get_plink_binary()
bfile     <- 'D:/Users/Admin/Documents/ISM_NTNU/RScript/reference-pop/EUR'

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
dfAlignLog <- data.table()

for (i in seq_along(keyExpName$id.exposure)) {

  target <- keyExpName$id.exposure[i]
  message("\n==== ", target, " ====")

  df <- dat %>% dplyr::filter(id.exposure == target)

  ## --- LD matrix ----------------------------------------------------------
  calc.rho <- ieugwasr::ld_matrix_local(
    variants     = unlist(df$SNP),
    bfile        = bfile,
    plink_bin    = plink_bin,
    with_alleles = TRUE
  )

  ## Repair "TRUE" written in place of the T allele. Applied unconditionally:
  ## the cause is type coercion when reading the .bim, which can bite any set
  ## whose alleles are all T in one column, not only single-variant ones.
  calc.rho <- fix_allele_names(calc.rho)

  n_missing <- length(setdiff(df$SNP, parse_ld_names(rownames(calc.rho))$SNP))
  if (n_missing > 0)
    message("  ", n_missing, " variant(s) absent from the reference panel")

  ## --- alignment ----------------------------------------------------------
  ## Handles single-SNP targets itself now, so there is one code path.
  a <- align_rho(df, calc.rho, frq = frq, verbose = TRUE)

  ## --- assertions ---------------------------------------------------------
  stopifnot(nrow(a$df) == nrow(a$rho), nrow(a$df) >= 1)
  stopifnot(!anyNA(a$df$beta.exposure), !anyNA(a$df$beta.outcome),
            !anyNA(a$df$se.exposure),   !anyNA(a$df$se.outcome))
  stopifnot(!anyNA(a$rho))
  if (nrow(a$rho) > 1) {
    stopifnot(identical(as.character(a$df$SNP), rownames(a$rho)))
    stopifnot(isTRUE(all.equal(a$rho, t(a$rho), check.attributes = FALSE)))
  }

  ## --- MR -----------------------------------------------------------------
  MRInputObject.cor <- MendelianRandomization::mr_input(
    bx          = a$df$beta.exposure,
    bxse        = a$df$se.exposure,
    by          = a$df$beta.outcome,
    byse        = a$df$se.outcome,
    correlation = a$rho
  )

  IVWObject.correl <- MendelianRandomization::mr_ivw(
    MRInputObject.cor,
    model        = "default",    # fixed effects at <4 SNPs, random at >=4
    distribution = "normal",
    alpha        = 0.05
  )

  ## --- sanity check on the standard error ---------------------------------
  ind <- ind_ivw(a$df$beta.exposure, a$df$beta.outcome, a$df$se.outcome)
  off <- if (nrow(a$rho) > 1) a$rho[upper.tri(a$rho)] else numeric(0)
  if (length(off) > 0 && IVWObject.correl$StdError < ind["se"] && mean(off) > 0)
    warning(target, ": generalised SE (", signif(IVWObject.correl$StdError, 3),
            ") is below independent IVW SE (", signif(ind["se"], 3),
            ") with mean r = ", signif(mean(off), 3), ". Check the matrix.")

  ## --- collect ------------------------------------------------------------
  ## Labels come from target/df, never from `a`, so a skipped or early-return
  ## alignment can never attribute a row to the wrong target.
  dfGenIVW <- rbind(dfGenIVW, data.table(
    id.exposure = target,
    id.outcome  = unique(df$id.outcome),
    outcome     = unique(df$outcome),
    exposure    = unique(df$exposure),
    method      = 'Generalized IVW',
    nsnp        = IVWObject.correl$SNPs,
    b           = IVWObject.correl$Estimate,
    se          = IVWObject.correl$StdError,
    pval        = IVWObject.correl$Pvalue,
    rse         = IVWObject.correl$RSE,
    IntermediatePheno = unique(df$IntermediatePheno)
  ))

  dfAlignLog <- rbind(dfAlignLog, data.table(
    id.exposure   = target,
    n_requested   = length(unique(df$SNP)),
    n_in_panel    = nrow(calc.rho),
    n_used        = nrow(a$df),
    n_flipped     = sum(a$sign == -1),
    n_dropped     = length(a$dropped),
    dropped_snps  = paste(a$dropped, collapse = ";"),
    single_snp    = isTRUE(a$single),
    se_ind_ivw    = unname(ind["se"]),
    mean_r        = if (length(off) > 0) mean(off) else NA_real_
  ))
}

print(dfAlignLog)
