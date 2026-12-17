## ---------------------------------------------------------------------------
## check_ld_alignment.R
##
## Three checks on whether the LD matrix used by generalised IVW is aligned to
## the effect alleles in the harmonised data.
##
## Why with_alleles = TRUE and --keep-allele-order are not enough:
##
##   --keep-allele-order  stops PLINK re-coding to the minor allele, so r is
##                        reported with respect to A1 as listed in the .bim.
##   with_alleles = TRUE  puts those panel alleles into the dimnames of the
##                        matrix ("rs123_A_G").
##
## Neither makes the panel's A1 the same allele as the effect allele in the
## harmonised data. Where they differ, that SNP's row AND column of the matrix
## must be multiplied by -1 before the matrix is used. The dimnames carry the
## information needed to do it; they do not do it. TwoSampleMR::harmonise_ld_dat()
## does do it -- so if you call that, these checks should pass. If the matrix
## goes straight from ld_matrix_local() into mr_ivw(..., correlation = ld), they
## probably will not.
##
## Run check_alignment(dat, ld) on the exact objects passed to the MR function.
## Run selftest() first to confirm the script behaves on data where the answer
## is known.
## ---------------------------------------------------------------------------


## --- generalised IVW (Burgess et al. 2016, correlated variants) -------------
gen_ivw <- function(bx, by, sey, R, random = TRUE) {
  stopifnot(length(bx) == length(by), length(by) == length(sey))
  stopifnot(nrow(R) == length(bx), ncol(R) == length(bx))
  Omega <- outer(sey, sey) * R
  Oi    <- solve(Omega)
  A     <- as.numeric(t(bx) %*% Oi %*% bx)
  beta  <- as.numeric(t(bx) %*% Oi %*% by) / A
  se    <- sqrt(1 / A)
  if (random && length(bx) > 2) {
    resid <- by - beta * bx
    phi   <- as.numeric(t(resid) %*% Oi %*% resid) / (length(bx) - 1)
    se    <- se * sqrt(max(1, phi))
  }
  c(beta = beta, se = se,
    lo = beta - 1.96 * se, hi = beta + 1.96 * se)
}

## --- independent IVW, for comparison ----------------------------------------
ind_ivw <- function(bx, by, sey, random = TRUE) {
  w    <- 1 / sey^2
  beta <- sum(w * bx * by) / sum(w * bx^2)
  se   <- sqrt(1 / sum(w * bx^2))
  if (random && length(bx) > 2) {
    phi <- sum(w * (by - beta * bx)^2) / (length(bx) - 1)
    se  <- se * sqrt(max(1, phi))
  }
  c(beta = beta, se = se)
}


## --- parse "rsid_A1_A2" dimnames --------------------------------------------
parse_ld_names <- function(nms) {
  parts <- strsplit(nms, "_", fixed = TRUE)
  k     <- sapply(parts, length)
  if (any(k < 3)) stop("LD dimnames lack alleles - was with_alleles = TRUE set?")
  data.frame(
    SNP      = sapply(parts, function(p) paste(p[seq_len(length(p) - 2)], collapse = "_")),
    panel_a1 = toupper(sapply(parts, function(p) p[length(p) - 1])),
    panel_a2 = toupper(sapply(parts, function(p) p[length(p)])),
    stringsAsFactors = FALSE
  )
}

comp <- function(a) chartr("ACGT", "TGCA", a)


## --- sign vector aligning the panel to the effect alleles -------------------
## Returns +1 (panel A1 is the effect allele), -1 (panel A1 is the other
## allele), or NA (alleles do not match, or palindromic and unresolvable).
alignment_signs <- function(info, ea, oa, resolve_palindromic = FALSE) {
  ea <- toupper(ea); oa <- toupper(oa)
  a1 <- info$panel_a1; a2 <- info$panel_a2
  s  <- rep(NA_real_, length(ea))

  snv1   <- (nchar(ea) == 1 & nchar(oa) == 1)
  same   <- (a1 == ea  & a2 == oa)
  swap   <- (a1 == oa  & a2 == ea)
  fsame  <- snv1 & (a1 == comp(ea) & a2 == comp(oa))
  fswap  <- snv1 & (a1 == comp(oa) & a2 == comp(ea))

  s[same  | fsame] <-  1
  s[swap  | fswap] <- -1

  ## palindromic SNPs (A/T, C/G): allele codes cannot settle strand, so the
  ## sign is not identifiable from the labels alone. Only single-base alleles
  ## can be palindromic; indels are matched on the exact strings above.
  snv <- (nchar(ea) == 1 & nchar(oa) == 1)
  pal <- snv & (ea == comp(oa))
  if (!resolve_palindromic) s[pal] <- NA_real_

  list(sign = s, palindromic = pal,
       mismatch = is.na(s) & !pal)
}


## --- the three checks --------------------------------------------------------
## dat: one row per SNP, columns SNP, effect_allele, other_allele,
##      beta.exposure, beta.outcome, se.outcome
##      (rename from your harmonised object before calling)
## ld : the matrix you pass to the MR function, dimnames "rsid_A1_A2"
check_alignment <- function(dat, ld, label = "", seed = 1, verbose = TRUE) {

  info <- parse_ld_names(rownames(ld))
  i    <- match(info$SNP, dat$SNP)
  if (any(is.na(i))) stop("SNPs in the LD matrix are missing from dat: ",
                          paste(info$SNP[is.na(i)], collapse = ", "))
  d <- dat[i, , drop = FALSE]

  al <- alignment_signs(info, d$effect_allele, d$other_allele)
  s  <- al$sign

  if (verbose) {
    cat("\n=====", label, "=====\n")
    cat(sprintf("SNPs: %d\n", nrow(d)))
    cat(sprintf("  panel A1 == effect allele : %d\n", sum(s ==  1, na.rm = TRUE)))
    cat(sprintf("  panel A1 == other allele  : %d   <- these rows/cols need -1\n",
                sum(s == -1, na.rm = TRUE)))
    if (any(al$palindromic))
      cat(sprintf("  palindromic (A/T, C/G)    : %d   <- sign not identifiable from labels\n",
                  sum(al$palindromic)))
    if (any(al$mismatch))
      cat(sprintf("  allele mismatch           : %d   <- %s\n", sum(al$mismatch),
                  paste(info$SNP[al$mismatch], collapse = ", ")))
  }

  ok <- !is.na(s)
  if (sum(ok) < 2) stop("fewer than two SNPs could be aligned")

  d2 <- d[ok, , drop = FALSE]; s2 <- s[ok]
  R_raw     <- ld[ok, ok, drop = FALSE]
  R_aligned <- R_raw * outer(s2, s2)

  bx  <- d2$beta.exposure; by <- d2$beta.outcome; sey <- d2$se.outcome

  res <- rbind(
    "independent IVW"        = c(ind_ivw(bx, by, sey), lo = NA, hi = NA)[c(1,2,3,4)],
    "gen IVW, matrix as-is"  = gen_ivw(bx, by, sey, R_raw),
    "gen IVW, aligned"       = gen_ivw(bx, by, sey, R_aligned)
  )

  if (verbose) {
    cat("\n")
    print(round(res, 4))
    if (all(s2 == 1)) {
      cat("\nNo SNP needed flipping, so the matrix was already aligned.\n")
    } else if (isTRUE(all.equal(unname(res[2, 1:2]), unname(res[3, 1:2])))) {
      cat("\nAligned and unaligned agree.\n")
    } else {
      cat("\n** The two generalised IVW rows differ, so alignment changes the result. **\n")
    }

    ## the smell test that does not need any of the above
    se_ind <- res[1, "se"]; se_gen <- res[2, "se"]
    offdiag <- R_aligned[upper.tri(R_aligned)]
    cat(sprintf("\nSE check: independent %.4f vs generalised (as-is) %.4f  [ratio %.2f]\n",
                se_ind, se_gen, se_gen / se_ind))
    cat(sprintf("Mean |r| off-diagonal (aligned): %.3f; mean r: %+.3f\n",
                mean(abs(offdiag)), mean(offdiag)))
    if (se_gen < se_ind && mean(offdiag) > 0)
      cat("** Instruments are positively correlated but the generalised SE is SMALLER\n",
          "   than the independent one. Accounting for positive LD should widen the\n",
          "   interval, not narrow it. This is the signature of a sign problem. **\n")
  }

  invisible(list(result = res, sign = s, info = info,
                 R_aligned = R_aligned, R_raw = R_raw))
}


## --- the decisive test: the answer must not depend on allele coding ---------
## Flip the effect/other allele of a random subset of SNPs (and the signs of
## both betas), re-align, re-estimate. A correctly aligned pipeline returns
## exactly the same estimate; that is what it means to be aligned.
coding_invariance <- function(dat, ld, seed = 1, verbose = TRUE) {
  set.seed(seed)
  base <- check_alignment(dat, ld, label = "original coding", verbose = FALSE)

  f <- sample(c(TRUE, FALSE), nrow(dat), replace = TRUE)
  d2 <- dat
  d2$effect_allele[f] <- dat$other_allele[f]
  d2$other_allele[f]  <- dat$effect_allele[f]
  d2$beta.exposure[f] <- -dat$beta.exposure[f]
  d2$beta.outcome[f]  <- -dat$beta.outcome[f]
  flip <- check_alignment(d2, ld, label = "recoded", verbose = FALSE)

  a <- base$result; b <- flip$result
  if (verbose) {
    cat("\n===== coding-invariance test =====\n")
    cat(sprintf("%d of %d SNPs recoded\n\n", sum(f), nrow(dat)))
    out <- cbind(original = a[, "beta"], recoded = b[, "beta"],
                 diff = a[, "beta"] - b[, "beta"])
    print(signif(out, 6))
    pass_aligned <- isTRUE(all.equal(a["gen IVW, aligned", "beta"],
                                     b["gen IVW, aligned", "beta"]))
    pass_raw     <- isTRUE(all.equal(a["gen IVW, matrix as-is", "beta"],
                                     b["gen IVW, matrix as-is", "beta"]))
    cat("\naligned matrix  : ", if (pass_aligned) "PASS" else "FAIL", "\n", sep = "")
    cat("matrix as-is    : ", if (pass_raw) "PASS" else "FAIL",
        if (!pass_raw) "   <- your pipeline is sensitive to allele coding" else "", "\n", sep = "")
  }
  invisible(list(original = a, recoded = b))
}


## --- self-test on simulated data (no PLINK needed) --------------------------
## Builds data where the truth is known: all SNPs positively correlated once
## coded to the effect allele, but with the panel coding half of them the other
## way round. The "as-is" matrix should fail; the aligned one should pass.
selftest <- function(n = 6, rho = 0.6, seed = 42) {
  set.seed(seed)
  R_aligned <- matrix(rho, n, n); diag(R_aligned) <- 1

  a1_eff <- rep(c("A", "C"), length.out = n)      # effect alleles, non-palindromic
  a2_oth <- rep(c("G", "T"), length.out = n)
  s_true <- sample(c(1, -1), n, replace = TRUE)   # panel coding vs effect allele

  panel_a1 <- ifelse(s_true == 1, a1_eff, a2_oth)
  panel_a2 <- ifelse(s_true == 1, a2_oth, a1_eff)
  snp      <- paste0("rs", seq_len(n))

  R_panel <- R_aligned * outer(s_true, s_true)    # what PLINK would return
  dimnames(R_panel) <- list(paste(snp, panel_a1, panel_a2, sep = "_"),
                            paste(snp, panel_a1, panel_a2, sep = "_"))

  bx  <- abs(rnorm(n, 1, 0.15))
  sey <- abs(rnorm(n, 0.10, 0.01))
  by  <- -0.5 * bx + as.numeric(t(chol(outer(sey, sey) * R_aligned)) %*% rnorm(n))

  dat <- data.frame(SNP = snp, effect_allele = a1_eff, other_allele = a2_oth,
                    beta.exposure = bx, beta.outcome = by, se.outcome = sey,
                    stringsAsFactors = FALSE)

  cat("Simulated truth: beta = -0.5, all SNPs positively correlated (r =", rho, ")\n")
  cat("Panel codes", sum(s_true == -1), "of", n, "SNPs to the opposite allele.\n")
  check_alignment(dat, R_panel, label = "selftest")
  coding_invariance(dat, R_panel)
  invisible(NULL)
}


## --- how to run it on the real thing ----------------------------------------
if (FALSE) {

  ## 1. The quick one, no PLINK: does the generalised SE behave?
  ##    Run per target. Positively correlated instruments should give a WIDER
  ##    interval than independent IVW, never a narrower one.

  ## 2. Build dat from the harmonised object actually used, e.g.
  dat <- data.frame(
    SNP           = h$SNP,
    effect_allele = h$effect_allele.exposure,
    other_allele  = h$other_allele.exposure,
    beta.exposure = h$beta.exposure,
    beta.outcome  = h$beta.outcome,
    se.outcome    = h$se.outcome,
    stringsAsFactors = FALSE
  )

  ld <- ieugwasr::ld_matrix_local(
    variants  = dat$SNP,
    bfile     = bfile,
    plink_bin = plink_bin,
    with_alleles = TRUE
  )

  check_alignment(dat, ld, label = "NPC1L1 / CKD")
  coding_invariance(dat, ld)

  ## 3. Repeat for every multi-SNP target, and for the unadjusted, Dudbridge
  ##    and SlopeHunter outcomes, since each is a different beta.outcome.
}
