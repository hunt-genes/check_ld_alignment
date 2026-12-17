## ---------------------------------------------------------------------------
## example_bb.R   (v2)
##
## The BB (beta-blocker) instrument from the CKD analysis: 5 SNPs, small enough
## to check by hand. The LD matrix and the alleles below are the real ones.
##
## This file is a worked example AND a regression test. It compares what the
## functions produce against the answer worked out by hand, and stops with an
## error if they disagree. Run it after any change to the code.
##
##   source("check_ld_alignment.R")
##   source("align_rho.R")          # optional, for the align_rho() section
##   source("example_bb.R")
##
## The betas are INVENTED (the real ones were not to hand when this was
## written). They are only used to show how the estimates move; the alignment
## itself does not depend on them. Everything else is real.
## ---------------------------------------------------------------------------

if (!exists("parse_ld_names")) stop("source('check_ld_alignment.R') first")


## --- the real LD matrix -----------------------------------------------------
## Note the row order: this is the order PLINK returned, NOT alphabetical.
bb_names <- c("rs11196549_A_G", "rs460718_G_A", "rs11196597_A_G",
              "rs17875473_T_C", "rs4359161_A_G")

bb_rho <- matrix(c(
   1.0000000,  0.1163890,  0.1491340, -0.0800577, -0.0233867,
   0.1163890,  1.0000000, -0.1081020,  0.1480840,  0.1954120,
   0.1491340, -0.1081020,  1.0000000, -0.1463190, -0.1375590,
  -0.0800577,  0.1480840, -0.1463190,  1.0000000, -0.0823198,
  -0.0233867,  0.1954120, -0.1375590, -0.0823198,  1.0000000),
  nrow = 5, byrow = TRUE, dimnames = list(bb_names, bb_names))


## --- the real alleles, in the order df came in (alphabetical) --------------
## This ordering difference is the point of section 1 below.
bb_dat <- data.frame(
  SNP           = c("rs11196549", "rs11196597", "rs17875473", "rs4359161", "rs460718"),
  effect_allele = c("A",          "A",          "T",          "G",         "G"),
  other_allele  = c("G",          "G",          "C",          "A",         "A"),
  ## invented from here down
  beta.exposure = c(0.42, 0.38, 0.55, 0.47, 0.51),
  se.exposure   = c(0.05, 0.05, 0.06, 0.05, 0.05),
  beta.outcome  = c(-0.012, 0.004, -0.021, 0.009, -0.006),
  se.outcome    = c(0.010, 0.011, 0.012, 0.010, 0.011),
  stringsAsFactors = FALSE
)


## ===========================================================================
## 1. Order
## ===========================================================================
## The matrix is in PLINK's order; the data frame is alphabetical. Passing the
## two to an MR function as they stand would attach rs460718's correlations to
## rs11196597's effect estimate, and so on down the vector.

cat("\n########## 1. order ##########\n")
same_order <- check_order(bb_dat, bb_rho)
stopifnot(identical(same_order, FALSE))     # they genuinely differ here
cat("\n(Expected: DIFFERENT ORDER. That is what this example is here to show.)\n")


## ===========================================================================
## 2. Signs, worked by hand
## ===========================================================================
## Comparing the panel alleles in the dimnames with the alleles in the data,
## in the MATRIX's order:
##
##   rs11196549   panel A/G   data A/G   -> panel A1 is the effect allele  -> +1
##   rs460718     panel G/A   data G/A   -> panel A1 is the effect allele  -> +1
##   rs11196597   panel A/G   data A/G   -> panel A1 is the effect allele  -> +1
##   rs17875473   panel T/C   data T/C   -> panel A1 is the effect allele  -> +1
##   rs4359161    panel A/G   data G/A   -> panel A1 is the OTHER allele   -> -1
##
## So one SNP flips. Its row and its column both change sign, which alters
## four off-diagonal entries (rs4359161 against each of the other four) and
## leaves the diagonal alone.

cat("\n########## 2. signs ##########\n")

info_bb <- parse_ld_names(rownames(bb_rho))
i_bb    <- match(info_bb$SNP, bb_dat$SNP)          # matrix order governs
s_bb    <- alignment_signs(info_bb,
                           bb_dat$effect_allele[i_bb],
                           bb_dat$other_allele[i_bb])$sign

expected_sign <- c(1, 1, 1, 1, -1)                 # worked by hand above
names(expected_sign) <- info_bb$SNP
print(setNames(s_bb, info_bb$SNP))
stopifnot(identical(as.numeric(s_bb), as.numeric(expected_sign)))
cat("signs match the hand-worked answer: PASS\n")

## none of these are palindromic, so nothing is dropped
stopifnot(!any(is.na(s_bb)))
cat("no palindromic or mismatched SNPs, all 5 retained: PASS\n")


## --- the aligned matrix, also worked by hand --------------------------------
expected_aligned <- matrix(c(
   1.0000000,  0.1163890,  0.1491340, -0.0800577,  0.0233867,
   0.1163890,  1.0000000, -0.1081020,  0.1480840, -0.1954120,
   0.1491340, -0.1081020,  1.0000000, -0.1463190,  0.1375590,
  -0.0800577,  0.1480840, -0.1463190,  1.0000000,  0.0823198,
   0.0233867, -0.1954120,  0.1375590,  0.0823198,  1.0000000),
  nrow = 5, byrow = TRUE)

got_aligned <- bb_rho * outer(s_bb, s_bb)
stopifnot(isTRUE(all.equal(unname(got_aligned), expected_aligned,
                           tolerance = 1e-7)))
cat("aligned matrix matches the hand-worked answer: PASS\n\n")
print(round(got_aligned, 7))
cat("\nFour entries changed sign, all of them rs4359161 against another SNP.\n")


## ===========================================================================
## 3. What it does to the estimates
## ===========================================================================
## From here on the invented betas are doing the work, so read the direction
## of travel rather than the numbers.

cat("\n########## 3. estimates (invented betas) ##########\n")
res_bb <- check_alignment(bb_dat, bb_rho, label = "BB example")

cat("\n########## 4. coding invariance ##########\n")
inv_bb <- coding_invariance(bb_dat, bb_rho)
cat("\nExpected: aligned PASS, matrix as-is FAIL, because one SNP is flipped.\n")


## ===========================================================================
## 5. align_rho(), the fix
## ===========================================================================
## Should reproduce exactly the matrix worked out by hand in section 2, and
## return the data in the matrix's order so the two can be used together.

if (exists("align_rho")) {
  cat("\n########## 5. align_rho() ##########\n")
  d <- bb_dat
  names(d)[names(d) == "effect_allele"] <- "effect_allele.exposure"
  names(d)[names(d) == "other_allele"]  <- "other_allele.exposure"

  a <- align_rho(d, bb_rho)                    # no frq needed, none palindromic

  stopifnot(isTRUE(all.equal(unname(a$rho), expected_aligned, tolerance = 1e-7)))
  cat("align_rho() reproduces the hand-worked matrix: PASS\n")

  stopifnot(identical(as.character(a$df$SNP), info_bb$SNP))
  cat("align_rho() returns the data in the matrix's order: PASS\n")

  stopifnot(isTRUE(check_order(
    data.frame(SNP = a$df$SNP, stringsAsFactors = FALSE),
    structure(a$rho, dimnames = list(
      paste(a$df$SNP, a$df$effect_allele.exposure, a$df$other_allele.exposure, sep = "_"),
      paste(a$df$SNP, a$df$effect_allele.exposure, a$df$other_allele.exposure, sep = "_"))),
    verbose = FALSE)))
  cat("order check now passes on the returned pair: PASS\n")
} else {
  cat("\n(align_rho.R not sourced, skipping section 5)\n")
}

cat("\nAll BB example checks passed.\n")
