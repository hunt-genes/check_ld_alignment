## ---------------------------------------------------------------------------
## package_route.R   (v2.3)
##
## The generalised IVW analysis written with package functions only, as a
## third independent benchmark, and a per-target comparison against
## align_rho().
##
## Route A (package only):
##   ieugwasr::ld_matrix(..., bfile=, plink_bin=)   -> dispatches to local panel
##   TwoSampleMR::harmonise_ld_dat(x, ld)           -> aligns alleles
##   MendelianRandomization::mr_ivw(...)
##
## Route B (ours):
##   align_rho(df, rho, frq)  -> same, plus palindromic resolution by frequency
##   MendelianRandomization::mr_ivw(...)
##
## WHAT TO EXPECT. harmonise_ld_dat() has no palindromic handling: an A/T or
## C/G SNP matches the reference in both orientations, passes its keep test,
## and has its flip decided by the allele labels alone. So the two routes
## should agree exactly on every target with no palindromic SNPs, and may
## differ only where there are some. If that is the pattern, both routes are
## validated and the difference isolates what the frequency step does. If they
## differ on a target with NO palindromic SNPs, something else is wrong and
## that is worth chasing.
##
## Two things Route A needs that are not obvious:
##
##   * harmonise_ld_dat() does NOT reorder. It subsets both objects to the
##     shared SNPs and then asserts the orders match
##     (stopifnot(all(snpnames[,1] == x$SNP))), stopping if they do not. So df
##     has to be put in the matrix's order first.
##   * it would hit the "TRUE" allele naming too, so fix_allele_names() is
##     applied before either route.
##
## Also note harmonise_ld_dat() flips the DATA (negating beta.exposure and
## beta.outcome) rather than the matrix, and does not flip eaf.exposure. The
## estimate is unaffected, but do not feed its output into anything that
## resolves strand by frequency afterwards.
##
##   source("check_ld_alignment.R"); source("align_rho.R")
##   source("package_route.R")
## ---------------------------------------------------------------------------

library(dplyr)
library(data.table)

stopifnot(exists("align_rho"), exists("fix_allele_names"))

ivw <- function(x, rho) {
  MendelianRandomization::mr_ivw(
    MendelianRandomization::mr_input(
      bx = x$beta.exposure, bxse = x$se.exposure,
      by = x$beta.outcome,  byse = x$se.outcome,
      correlation = rho),
    model = "default", distribution = "normal", alpha = 0.05)
}

dfCompare <- data.table()

for (i in seq_along(keyExpName$id.exposure)) {

  target <- keyExpName$id.exposure[i]
  message("\n==== ", target, " ====")
  df <- dat %>% dplyr::filter(id.exposure == target)

  ## --- shared: LD matrix, with the allele-name repair ----------------------
  rho <- ieugwasr::ld_matrix(
    variants  = unlist(df$SNP),
    bfile     = bfile,          # non-NULL, so this dispatches to the local panel
    plink_bin = plink_bin
  )
  rho  <- fix_allele_names(rho)
  info <- parse_ld_names(rownames(rho))

  ## How many palindromic SNPs? This is what any difference should track.
  al    <- alignment_signs(info, toupper(df$effect_allele.exposure[match(info$SNP, df$SNP)]),
                                 toupper(df$other_allele.exposure[match(info$SNP, df$SNP)]))
  n_pal <- sum(al$palindromic)

  ## --- Route A: package functions only -------------------------------------
  resA <- NULL
  if (nrow(rho) == 1) {
    ## one variant: the matrix is [1], alignment is vacuous, Wald ratio
    resA <- ivw(df[match(info$SNP, df$SNP), , drop = FALSE], rho)
  } else {
    dfA <- df[match(info$SNP, df$SNP), , drop = FALSE]   # matrix order governs
    outA <- TwoSampleMR::harmonise_ld_dat(dfA, rho)
    if (is.null(outA)) {
      message("  harmonise_ld_dat() returned NULL for ", target)
    } else {
      resA <- ivw(outA$x, outA$ld)
    }
  }

  ## --- Route B: ours --------------------------------------------------------
  b    <- align_rho(df, rho, frq = frq, verbose = FALSE)
  resB <- ivw(b$df, b$rho)

  ## --- compare ---------------------------------------------------------------
  dfCompare <- rbind(dfCompare, data.table(
    id.exposure = target,
    n_snp       = nrow(rho),
    n_palindromic = n_pal,
    n_used_pkg  = if (is.null(resA)) NA_integer_ else resA$SNPs,
    n_used_ours = resB$SNPs,
    b_pkg       = if (is.null(resA)) NA_real_ else resA$Estimate,
    b_ours      = resB$Estimate,
    se_pkg      = if (is.null(resA)) NA_real_ else resA$StdError,
    se_ours     = resB$StdError,
    b_diff      = if (is.null(resA)) NA_real_ else resA$Estimate - resB$Estimate,
    se_diff     = if (is.null(resA)) NA_real_ else resA$StdError - resB$StdError
  ))
}

dfCompare[, agree := !is.na(b_diff) & abs(b_diff) < 1e-8 & abs(se_diff) < 1e-8]
print(dfCompare)

## --- the pattern to check ---------------------------------------------------
cat("\nTargets with no palindromic SNPs: ",
    sum(dfCompare$n_palindromic == 0), " of which agree: ",
    sum(dfCompare$n_palindromic == 0 & dfCompare$agree), "\n", sep = "")
cat("Targets with palindromic SNPs:    ",
    sum(dfCompare$n_palindromic > 0), " of which agree: ",
    sum(dfCompare$n_palindromic > 0 & dfCompare$agree), "\n", sep = "")

bad <- dfCompare[n_palindromic == 0 & !agree]
if (nrow(bad) > 0) {
  cat("\n** These targets have NO palindromic SNPs but the two routes disagree.\n",
      "   The frequency step cannot explain it, so something else is wrong. **\n", sep = "")
  print(bad)
} else {
  cat("\nEvery disagreement is on a target with palindromic SNPs, which is the\n",
      "expected pattern: the package does not resolve those, align_rho() does.\n", sep = "")
}
