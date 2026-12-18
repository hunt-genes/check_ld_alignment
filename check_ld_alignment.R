## ---------------------------------------------------------------------------
## check_ld_alignment.R   (v2)
##
## Checks that the LD matrix used in generalised (LD-aware) IVW lines up with
## the harmonised data it is paired with.
##
## There are TWO ways this can go wrong, and they are independent:
##
##   (1) ORDER.  The beta vector and the correlation matrix are in different
##       row orders, so correlations are attached to the wrong SNPs. Nothing
##       warns you. check_order() tests this.
##
##   (2) SIGN.   The reference panel codes a SNP to the opposite allele from
##       the harmonised data, so the sign of r is wrong for that SNP's row and
##       column. check_alignment() and coding_invariance() test this.
##
## Note that check_alignment() REPAIRS the order internally before testing the
## signs, so it cannot detect problem (1) in your pipeline. Run check_order()
## separately, on the objects as they reach the MR call.
##
## Why `with_alleles = TRUE` and `--keep-allele-order` do not settle it:
##
##   --keep-allele-order   stops PLINK re-coding to the minor allele, so r is
##                         reported with respect to A1 as listed in the .bim.
##                         Needed in PLINK 1.9. Keep it.
##   with_alleles = TRUE   writes those panel alleles into the dimnames
##                         ("rs123_A_G"). Default in ld_matrix_local().
##
## Both are correct and both are necessary. Neither makes the panel's A1 the
## same allele as the effect allele in your data. Where they differ, that
## SNP's row AND column must be multiplied by -1. The dimnames carry the
## information needed to do it; they do not do it.
##
## Quick start:
##   source("check_ld_alignment.R")
##   selftest()                      # simulated data, known answer
##   source("example_bb.R")          # the real 5-SNP BB example
##
## Then on your own objects:
##   check_order(dat, rho)
##   check_alignment(dat, rho)
##   coding_invariance(dat, rho)
##
## v2: added check_order(); clearer output wording; more explanation.
## ---------------------------------------------------------------------------


## ===========================================================================
## 1. Estimators
## ===========================================================================

## Generalised IVW for correlated variants (Burgess et al. 2016).
##
##   Omega = (se_y se_y') * R      variance-covariance of the outcome effects,
##                                 the outer product of the standard errors
##                                 multiplied elementwise by the correlations
##   beta  = (bx' Omega^-1 bx)^-1 bx' Omega^-1 by
##   se    = sqrt((bx' Omega^-1 bx)^-1)
##
## R enters through Omega, so a wrong sign anywhere in R feeds straight into
## both the estimate and its standard error.
## model mirrors MendelianRandomization::mr_ivw exactly:
##   "fixed"   residual standard error fixed at 1
##   "random"  multiplicative random effects, floored at 1 (never deflates)
##   "default" fixed with 3 variants or fewer, random with 4 or more
gen_ivw <- function(bx, by, sey, R, model = c("default", "random", "fixed")) {
  model <- match.arg(model)
  stopifnot(length(bx) == length(by), length(by) == length(sey))
  stopifnot(nrow(R) == length(bx), ncol(R) == length(bx))

  n <- length(bx)
  if (model == "default") model <- if (n < 4) "fixed" else "random"

  Omega <- outer(sey, sey) * R
  Oi    <- solve(Omega)
  A     <- as.numeric(t(bx) %*% Oi %*% bx)
  beta  <- as.numeric(t(bx) %*% Oi %*% by) / A
  se    <- sqrt(1 / A)

  ## Inflate the SE if the variants disagree more than their standard errors
  ## allow. Never deflate it (hence max(1, .)), matching the package.
  if (model == "random" && n > 1) {
    resid <- by - beta * bx
    phi   <- as.numeric(t(resid) %*% Oi %*% resid) / (n - 1)
    se    <- se * sqrt(max(1, phi))
  }
  c(beta = beta, se = se, lo = beta - 1.96 * se, hi = beta + 1.96 * se)
}

## Ordinary IVW, which ignores LD entirely. Used here as a reference point:
## it cannot be affected by the LD matrix, so it should be identical however
## the matrix is ordered or signed. If it ever moves, something else is wrong.
ind_ivw <- function(bx, by, sey, model = c("default", "random", "fixed")) {
  model <- match.arg(model)
  n <- length(bx)
  if (model == "default") model <- if (n < 4) "fixed" else "random"
  w    <- 1 / sey^2
  beta <- sum(w * bx * by) / sum(w * bx^2)
  se   <- sqrt(1 / sum(w * bx^2))
  if (model == "random" && n > 1) {
    phi <- sum(w * (by - beta * bx)^2) / (n - 1)
    se  <- se * sqrt(max(1, phi))
  }
  c(beta = beta, se = se)
}


## ===========================================================================
## 2. Reading the matrix dimnames
## ===========================================================================

## ld_matrix_local(..., with_alleles = TRUE) names each row "rsid_A1_A2",
## where A1 and A2 are the panel's alleles, A1 being the one r refers to.
## Split that into its three parts. (rsIDs containing "_" are handled by
## taking the last two fields as the alleles.)
parse_ld_names <- function(nms) {
  parts <- strsplit(nms, "_", fixed = TRUE)
  k     <- sapply(parts, length)
  if (any(k < 3))
    stop("LD dimnames have no alleles - was with_alleles = TRUE set?")
  data.frame(
    SNP      = sapply(parts, function(p) paste(p[seq_len(length(p) - 2)], collapse = "_")),
    panel_a1 = fix_true(toupper(sapply(parts, function(p) p[length(p) - 1]))),
    panel_a2 = fix_true(toupper(sapply(parts, function(p) p[length(p)]))),
    stringsAsFactors = FALSE
  )
}

## ld_matrix_local() can return "TRUE" where the allele is T. The cause is
## type coercion when the .bim allele column is read: a column whose values
## are all "T" is taken for logical, and TRUE is pasted into the dimname. It
## shows up most often with a single variant, but any set whose alleles are
## all T in one column can trigger it. Repair it rather than working around
## it per target.
fix_true <- function(a) {
  a[a == "TRUE"]  <- "T"
  a[a == "FALSE"] <- "F"
  a
}

## Repair the dimnames of a matrix in place, for code that compares pasted
## "rsid_A1_A2" strings against rownames(rho) directly.
fix_allele_names <- function(rho) {
  nm <- rownames(rho)
  if (is.null(nm)) return(rho)
  info <- parse_ld_names(nm)                     # parse_ld_names repairs alleles
  nm2  <- paste(info$SNP, info$panel_a1, info$panel_a2, sep = "_")
  dimnames(rho) <- list(nm2, nm2)
  rho
}

## complement of a DNA base: A<->T, C<->G
comp <- function(a) chartr("ACGT", "TGCA", a)


## ===========================================================================
## 3. Problem (1): order
## ===========================================================================

## Does the matrix sit in the same order as the data it will be paired with?
##
## The MR function takes a vector of betas and a matrix of correlations and
## assumes element i of the vector corresponds to row i of the matrix. It has
## no way to check this, because the vector carries no names. If df is sorted
## one way (often alphabetically) and PLINK returned the matrix another way
## (often by position), every correlation is attached to the wrong SNP.
check_order <- function(dat, rho, verbose = TRUE) {
  info    <- parse_ld_names(rownames(rho))
  same    <- identical(info$SNP, as.character(dat$SNP))
  if (verbose) {
    cat("\n===== order check =====\n")
    cat("matrix: ", paste(utils::head(info$SNP, 8), collapse = ", "),
        if (length(info$SNP) > 8) ", ..." else "", "\n", sep = "")
    cat("data  : ", paste(utils::head(as.character(dat$SNP), 8), collapse = ", "),
        if (nrow(dat) > 8) ", ..." else "", "\n", sep = "")
    if (same) {
      cat("\nSame order. Safe to pass the beta vector and the matrix together.\n")
    } else {
      cat("\n** DIFFERENT ORDER. **\n",
          "If these two objects go into the MR call as they are, the\n",
          "correlations are attached to the wrong SNPs. Reorder the data to\n",
          "the matrix (the matrix row order governs) before estimating:\n",
          "    dat <- dat[match(parse_ld_names(rownames(rho))$SNP, dat$SNP), ]\n",
          "or use align_rho(), which returns the pair already matched.\n", sep = "")
    }
  }
  invisible(same)
}


## ===========================================================================
## 4. Problem (2): signs
## ===========================================================================

## For each SNP, work out whether the panel's A1 is the effect allele (+1) or
## the other allele (-1).
##
## Returns NA where it cannot be decided:
##   - alleles do not match at all (different variant, indel coding, etc.)
##   - the SNP is palindromic (A/T or C/G), where the labels are the same on
##     either strand and so carry no information about which is which.
##     align_rho() can resolve these using allele frequencies.
## assume_same_strand: for palindromic SNPs only, take the labels at face
##   value instead of returning NA. Only justified when no NON-palindromic SNP
##   in the set needed complementing to match the panel -- see $complemented.
alignment_signs <- function(info, ea, oa, assume_same_strand = FALSE) {
  ea <- toupper(ea); oa <- toupper(oa)
  a1 <- info$panel_a1; a2 <- info$panel_a2
  s  <- rep(NA_real_, length(ea))

  snv1  <- (nchar(ea) == 1 & nchar(oa) == 1)   # strand flips only make sense for SNVs
  pal   <- snv1 & (ea == comp(oa))             # A/T or C/G

  same  <- (a1 == ea & a2 == oa)               # panel A1 is the effect allele
  swap  <- (a1 == oa & a2 == ea)               # panel A1 is the other allele
  fsame <- snv1 & (a1 == comp(ea) & a2 == comp(oa))   # same, but other strand
  fswap <- snv1 & (a1 == comp(oa) & a2 == comp(ea))   # swapped, other strand

  s[same | fsame] <-  1
  s[swap | fswap] <- -1

  ## For a palindromic SNP both patterns match at once (A/T on one strand is
  ## T/A on the other), so the assignments above are meaningless there.
  s[pal] <- NA_real_
  if (assume_same_strand && any(pal))
    s[pal] <- ifelse(a1[pal] == ea[pal], 1, -1)

  ## Did any NON-palindromic SNP only match after complementing? If none did,
  ## the panel and the data are on the same strand throughout this set, which
  ## is the evidence for assume_same_strand.
  complemented <- !pal & !(same | swap) & (fsame | fswap)

  list(sign = s, palindromic = pal, complemented = complemented,
       mismatch = is.na(s) & !pal)
}


## Audit the alignment and show what difference it makes.
##
## dat needs: SNP, effect_allele, other_allele, beta.exposure, beta.outcome,
##            se.outcome   (rename from the harmonised object before calling)
## rho: the matrix you pass to the MR function, dimnames "rsid_A1_A2"
##
## NOTE: this reorders dat to the matrix internally, so it tests signs with
## the order already correct. Use check_order() on your own objects.
check_alignment <- function(dat, rho, label = "",
                            model = c("default", "random", "fixed"),
                            verbose = TRUE) {
  model <- match.arg(model)

  info <- parse_ld_names(rownames(rho))
  i    <- match(info$SNP, dat$SNP)
  if (any(is.na(i)))
    stop("SNPs in the LD matrix are missing from dat: ",
         paste(info$SNP[is.na(i)], collapse = ", "))

  order_was_same <- identical(info$SNP, as.character(dat$SNP))
  d  <- dat[i, , drop = FALSE]          # <- the silent repair
  al <- alignment_signs(info, d$effect_allele, d$other_allele)
  s  <- al$sign

  ## A single variant has no off-diagonal entries: the matrix is [1], and
  ## flipping its sign gives (-1)(-1)*1 = 1. Alignment is therefore vacuous,
  ## and the estimate is the Wald ratio however the allele is coded. Say so
  ## and return rather than failing on an unresolvable palindromic SNP.
  if (length(s) == 1) {
    if (verbose) {
      cat("\n=====", label, "=====\n")
      cat("Single variant: the LD matrix is 1x1, so sign and order are\n",
          "vacuous and the estimate is the Wald ratio. Nothing to check.\n", sep = "")
    }
    return(invisible(list(result = NULL, sign = 1, info = info,
                          R_aligned = rho, R_raw = rho,
                          order_was_same = TRUE, single = TRUE)))
  }

  if (verbose) {
    cat("\n=====", label, "=====\n")
    cat(sprintf("SNPs in matrix: %d   (retained for estimation: %d)\n",
                nrow(d), sum(!is.na(s))))
    cat(sprintf("  panel A1 == effect allele : %d\n", sum(s ==  1, na.rm = TRUE)))
    cat(sprintf("  panel A1 == other allele  : %d   <- these rows/cols need -1\n",
                sum(s == -1, na.rm = TRUE)))
    if (any(al$palindromic))
      cat(sprintf("  palindromic (A/T, C/G)    : %d   <- dropped here; align_rho() can resolve by frequency\n",
                  sum(al$palindromic)))
    cat(sprintf("  matched only by complementing: %d   <- %s\n", sum(al$complemented),
                if (sum(al$complemented) == 0)
                  "panel and data share a strand throughout this set"
                else "panel and data differ in strand for some SNPs"))
    if (any(al$mismatch))
      cat(sprintf("  allele mismatch           : %d   <- %s\n", sum(al$mismatch),
                  paste(info$SNP[al$mismatch], collapse = ", ")))
    if (!order_was_same)
      cat("\nNOTE: dat was not in the matrix's order; it has been reordered here\n",
          "      so the signs can be tested. Your pipeline will NOT do this on\n",
          "      its own - run check_order() on the objects as they reach the\n",
          "      MR call.\n", sep = "")
  }

  ok <- !is.na(s)
  if (sum(ok) < 2) stop("fewer than two SNPs could be aligned")

  d2 <- d[ok, , drop = FALSE]; s2 <- s[ok]
  R_raw     <- rho[ok, ok, drop = FALSE]
  R_aligned <- R_raw * outer(s2, s2)       # flips row i and column i where s = -1

  bx <- d2$beta.exposure; by <- d2$beta.outcome; sey <- d2$se.outcome

  ## model defaults to the package's own rule, so these rows are comparable
  ## with whatever mr_ivw() returns for the same target.
  res <- rbind(
    "independent IVW"       = c(ind_ivw(bx, by, sey, model = model), lo = NA, hi = NA),
    "gen IVW, matrix as-is" = gen_ivw(bx, by, sey, R_raw,     model = model),
    "gen IVW, aligned"      = gen_ivw(bx, by, sey, R_aligned, model = model)
  )

  if (verbose) {
    cat("\n"); print(round(res, 4))
    if (all(s2 == 1)) {
      cat("\nNo SNP needed flipping, so the matrix was already correctly signed.\n")
    } else if (isTRUE(all.equal(unname(res[2, 1:2]), unname(res[3, 1:2])))) {
      cat("\nAligned and unaligned agree.\n")
    } else {
      cat("\n** The two generalised IVW rows differ, so alignment changes the result. **\n")
    }

    ## A quick sanity check that needs none of the above: accounting for
    ## positive LD should WIDEN the interval, because correlated instruments
    ## carry less independent information than their count suggests.
    se_ind  <- res[1, "se"]; se_gen <- res[2, "se"]
    offdiag <- R_aligned[upper.tri(R_aligned)]
    cat(sprintf("\nSE check: independent %.4f vs generalised (as-is) %.4f  [ratio %.2f]\n",
                se_ind, se_gen, se_gen / se_ind))
    cat(sprintf("Mean |r| off-diagonal (aligned): %.3f; mean r: %+.3f\n",
                mean(abs(offdiag)), mean(offdiag)))
    if (se_gen < se_ind && mean(offdiag) > 0)
      cat("** Instruments are positively correlated but the generalised SE is SMALLER\n",
          "   than the independent one. That should not happen. It is the signature\n",
          "   of a sign or order problem. **\n", sep = "")
  }

  invisible(list(result = res, sign = s, info = info,
                 R_aligned = R_aligned, R_raw = R_raw,
                 order_was_same = order_was_same))
}


## The decisive test.
##
## Which allele you call the "effect" allele is arbitrary: relabel it, negate
## both betas, and every MR estimate should come back identical. A pipeline
## that moves when you do this is not aligned, and the sign of its estimate is
## an artefact of a convention rather than a property of the data.
coding_invariance <- function(dat, rho, seed = 1, verbose = TRUE) {
  if (nrow(dat) < 2) {
    if (verbose)
      cat("\n===== coding-invariance test =====\nSingle variant: nothing to test.\n")
    return(invisible(NULL))
  }
  set.seed(seed)
  base <- check_alignment(dat, rho, verbose = FALSE)

  f  <- sample(c(TRUE, FALSE), nrow(dat), replace = TRUE)
  d2 <- dat
  d2$effect_allele[f] <- dat$other_allele[f]
  d2$other_allele[f]  <- dat$effect_allele[f]
  d2$beta.exposure[f] <- -dat$beta.exposure[f]
  d2$beta.outcome[f]  <- -dat$beta.outcome[f]
  flip <- check_alignment(d2, rho, verbose = FALSE)

  a <- base$result; b <- flip$result
  if (verbose) {
    cat("\n===== coding-invariance test =====\n")
    cat(sprintf("%d of %d SNPs had effect/other allele swapped for this test\n",
                sum(f), nrow(dat)))
    cat("(this is the relabelling the test applies; no SNP is excluded by it)\n\n")
    print(signif(cbind(original = a[, "beta"], recoded = b[, "beta"],
                       diff = a[, "beta"] - b[, "beta"]), 6))
    pass_aligned <- isTRUE(all.equal(a["gen IVW, aligned", "beta"],
                                     b["gen IVW, aligned", "beta"]))
    pass_raw     <- isTRUE(all.equal(a["gen IVW, matrix as-is", "beta"],
                                     b["gen IVW, matrix as-is", "beta"]))
    cat("\naligned matrix  : ", if (pass_aligned) "PASS" else "FAIL", "\n", sep = "")
    cat("matrix as-is    : ", if (pass_raw) "PASS" else "FAIL",
        if (!pass_raw) "   <- the estimate depends on arbitrary allele coding" else "",
        "\n", sep = "")
  }
  invisible(list(original = a, recoded = b))
}


## ===========================================================================
## 5. Self-test on simulated data
## ===========================================================================

## All SNPs positively correlated once coded to the effect allele, but the
## panel codes a random half of them the other way round. The aligned matrix
## should pass and the matrix as-is should fail, and the misaligned standard
## error should come out below the independent IVW one.
selftest <- function(n = 6, rho_val = 0.6, seed = 42) {
  set.seed(seed)
  R_aligned <- matrix(rho_val, n, n); diag(R_aligned) <- 1

  a1_eff <- rep(c("A", "C"), length.out = n)      # non-palindromic pairs
  a2_oth <- rep(c("G", "T"), length.out = n)
  s_true <- sample(c(1, -1), n, replace = TRUE)

  panel_a1 <- ifelse(s_true == 1, a1_eff, a2_oth)
  panel_a2 <- ifelse(s_true == 1, a2_oth, a1_eff)
  snp      <- paste0("rs", seq_len(n))
  nm       <- paste(snp, panel_a1, panel_a2, sep = "_")

  R_panel <- R_aligned * outer(s_true, s_true)    # what PLINK would return
  dimnames(R_panel) <- list(nm, nm)

  bx  <- abs(rnorm(n, 1, 0.15))
  sey <- abs(rnorm(n, 0.10, 0.01))
  by  <- -0.5 * bx + as.numeric(t(chol(outer(sey, sey) * R_aligned)) %*% rnorm(n))

  dat <- data.frame(SNP = snp, effect_allele = a1_eff, other_allele = a2_oth,
                    beta.exposure = bx, beta.outcome = by, se.outcome = sey,
                    stringsAsFactors = FALSE)

  cat("Simulated truth: beta = -0.5, all SNPs positively correlated (r =",
      rho_val, ")\n")
  cat("The panel codes", sum(s_true == -1), "of", n, "SNPs to the opposite allele.\n")
  check_alignment(dat, R_panel, label = "selftest")
  coding_invariance(dat, R_panel)
  invisible(NULL)
}


## ===========================================================================
## 6. Running it on the real analysis
## ===========================================================================
if (FALSE) {

  dat <- data.frame(
    SNP           = h$SNP,
    effect_allele = h$effect_allele.exposure,
    other_allele  = h$other_allele.exposure,
    beta.exposure = h$beta.exposure,
    beta.outcome  = h$beta.outcome,
    se.outcome    = h$se.outcome,
    stringsAsFactors = FALSE
  )

  rho <- ieugwasr::ld_matrix_local(variants = dat$SNP, bfile = bfile,
                                   plink_bin = plink_bin, with_alleles = TRUE)

  check_order(dat, rho)         # problem (1) - run this on the real objects
  check_alignment(dat, rho)     # problem (2)
  coding_invariance(dat, rho)

  ## Repeat for every multi-SNP target, and for each outcome separately
  ## (unadjusted, Dudbridge, SlopeHunter), since each has its own beta.outcome.
}
