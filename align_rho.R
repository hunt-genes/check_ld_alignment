## ---------------------------------------------------------------------------
## align_rho.R   (v2)
##
## The fix. One call, placed between building the LD matrix and calling the MR
## function, that repairs both failure modes:
##
##   (1) ORDER  - reorders the data to the matrix, because the matrix row order
##                governs. The pair it returns is matched, which is why you
##                must use a$df and a$rho together from then on.
##   (2) SIGN   - multiplies row i and column i by -1 wherever the panel codes
##                SNP i to the opposite allele, and resolves palindromic SNPs
##                by allele frequency instead of dropping them.
##
## Requires check_ld_alignment.R for parse_ld_names() and alignment_signs():
##
##   source("check_ld_alignment.R")
##   source("align_rho.R")
##
## v2: more explanation; worked through in example_bb.R.
## ---------------------------------------------------------------------------


## --- panel allele frequencies ------------------------------------------------
## Produced once for the whole reference panel:
##
##   plink --bfile <bfile> --freq --keep-allele-order --out ref_panel
##
## The .frq file has CHR SNP A1 A2 MAF NCHROBS. With --keep-allele-order, A1 is
## the allele as listed in the .bim, and MAF is its frequency -- so despite the
## column name it is the frequency of A1, not necessarily of the minor allele.
## That is exactly what we need, because the LD matrix is anchored to A1 too.
read_plink_frq <- function(path) {
  f <- read.table(path, header = TRUE, stringsAsFactors = FALSE)
  data.frame(SNP = f$SNP, frq_a1 = as.numeric(f$MAF), stringsAsFactors = FALSE)
}


## --- align -------------------------------------------------------------------
## df    harmonised data: SNP, effect_allele.exposure, other_allele.exposure,
##       and eaf.exposure if you want palindromic SNPs resolved rather than
##       dropped. Any other columns are carried through untouched.
## rho   matrix from ld_matrix_local(..., with_alleles = TRUE)
## frq   optional, from read_plink_frq(). Without it palindromic SNPs are dropped.
## ambig frequencies inside this window are too close to 0.5 to tell the two
##       alleles apart, so those SNPs are dropped whatever frq says.
##
## Returns: df (reordered, filtered), rho (aligned, same order), the sign
## vector used, and the names of any SNPs dropped.
## assume_same_strand  for palindromic SNPs, take the panel labels at face
##       value. Only justified when no non-palindromic SNP in the set needed
##       complementing, which the function reports. Use it when frequencies
##       are unavailable and you would otherwise drop usable SNPs.
##
## NOTE ON harmonise_data(): TwoSampleMR's harmonisation aligns the EXPOSURE to
## the OUTCOME, using EAF to infer strand for palindromes (action = 2). That is
## a different pair of objects from the one here, which is the harmonised data
## against the REFERENCE PANEL -- a third object harmonise_data never saw. So
## this is not a repeat of that work, it is the same kind of inference against
## a different reference. What harmonise_data does buy you: with action = 2 the
## palindromic SNPs left in dat are the ones whose EAF was informative, so the
## frequency step below will usually succeed rather than drop them. The default
## window here (0.42, 0.58) is the same 0.5 +/- 0.08 that TwoSampleMR uses.
align_rho <- function(df, rho, frq = NULL, ambig = c(0.42, 0.58),
                      eaf_col = "eaf.exposure", assume_same_strand = FALSE,
                      verbose = TRUE) {

  info <- parse_ld_names(rownames(rho))
  i    <- match(info$SNP, df$SNP)
  if (any(is.na(i)))
    stop("SNPs in the LD matrix are missing from df: ",
         paste(info$SNP[is.na(i)], collapse = ", "))

  ## Single variant: the matrix is [1] and flipping gives (-1)(-1)*1 = 1, so
  ## the sign cannot affect anything and a palindromic SNP need not be
  ## resolved. Return it unchanged instead of dropping it.
  if (nrow(rho) == 1) {
    if (verbose) cat("align_rho: 1 SNP, alignment vacuous (1x1 matrix)\n")
    return(list(df = df[i, , drop = FALSE], rho = rho,
                sign = 1, dropped = character(0), single = TRUE))
  }

  ## --- (1) order ------------------------------------------------------------
  ## The matrix order governs: reordering a matrix means permuting rows AND
  ## columns together, which is easy to get wrong, whereas reordering a data
  ## frame is a single subset. So the data moves to the matrix.
  order_was_same <- identical(info$SNP, as.character(df$SNP))
  df <- df[i, , drop = FALSE]

  ## --- (2) signs ------------------------------------------------------------
  ea  <- toupper(df$effect_allele.exposure)
  oa  <- toupper(df$other_allele.exposure)
  al  <- alignment_signs(info, ea, oa, assume_same_strand = assume_same_strand)
  s   <- al$sign
  pal <- al$palindromic

  ## Evidence for or against the same-strand assumption: if no non-palindromic
  ## SNP needed complementing, the panel and the data agree on strand here.
  n_comp <- sum(al$complemented)
  if (verbose && any(pal) && !assume_same_strand && is.null(frq))
    message("Non-palindromic SNPs needing a strand flip: ", n_comp,
            if (n_comp == 0)
              ". None, so assume_same_strand = TRUE would be defensible here."
            else ". Strand differs for some SNPs, so do NOT assume same strand.")
  if (assume_same_strand && n_comp > 0)
    warning("assume_same_strand = TRUE, but ", n_comp,
            " non-palindromic SNP(s) needed complementing. The assumption looks wrong here.")

  ## Palindromic SNPs (A/T, C/G) read the same on either strand, so the labels
  ## cannot say whether the panel's A1 is the effect allele. Frequencies can,
  ## provided neither is near 0.5: if the panel A1 frequency and the effect
  ## allele frequency fall on the SAME side of 0.5 then panel A1 is the effect
  ## allele (+1), and if they fall on opposite sides it is the other allele
  ## (-1). This holds whichever way round the panel happens to list the pair.
  n_resolved <- 0L
  if (any(pal)) {
    if (is.null(frq) || !eaf_col %in% names(df)) {
      if (verbose)
        message("No frequencies supplied, so ", sum(pal),
                " palindromic SNP(s) will be dropped.")
    } else {
      f1  <- frq$frq_a1[match(info$SNP, frq$SNP)]
      eaf <- as.numeric(df[[eaf_col]])
      ok  <- pal & !is.na(f1) & !is.na(eaf) &
             (eaf < ambig[1] | eaf > ambig[2]) &
             (f1  < ambig[1] | f1  > ambig[2])
      s[ok] <- ifelse((f1[ok] - 0.5) * (eaf[ok] - 0.5) > 0, 1, -1)
      n_resolved <- sum(ok)
    }
  }

  ## --- QC -------------------------------------------------------------------
  ## On NON-palindromic SNPs the labels and the frequencies should agree. If
  ## they do not, the harmonisation upstream is suspect and no amount of
  ## matrix alignment will fix it.
  if (!is.null(frq) && eaf_col %in% names(df)) {
    f1  <- frq$frq_a1[match(info$SNP, frq$SNP)]
    eaf <- as.numeric(df[[eaf_col]])
    chk <- !pal & !is.na(s) & !is.na(f1) & !is.na(eaf) &
           (eaf < ambig[1] | eaf > ambig[2]) & (f1 < ambig[1] | f1 > ambig[2])
    if (any(chk)) {
      s_frq <- ifelse((f1[chk] - 0.5) * (eaf[chk] - 0.5) > 0, 1, -1)
      bad   <- which(chk)[s_frq != s[chk]]
      if (length(bad) && verbose)
        warning("Label and frequency disagree on sign for: ",
                paste(info$SNP[bad], collapse = ", "),
                ". Check harmonisation for these SNPs.")
    }
  }

  keep <- !is.na(s)
  if (sum(keep) < 2) stop("fewer than two SNPs could be aligned")

  ## outer(s, s) is +1 where both SNPs keep their coding or both flip, and -1
  ## where exactly one flips -- which is precisely the rule for the sign of a
  ## correlation when you recode an allele.
  rho_aligned <- rho[keep, keep, drop = FALSE] * outer(s[keep], s[keep])
  dimnames(rho_aligned) <- list(info$SNP[keep], info$SNP[keep])

  if (verbose) {
    cat(sprintf("align_rho: %d in, %d kept (%d flipped, %d palindromic resolved, %d dropped)\n",
                nrow(df), sum(keep), sum(s[keep] == -1), n_resolved, sum(!keep)))
    if (!order_was_same)
      cat("  data reordered to the matrix - use the returned df, not the original\n")
    if (any(!keep))
      cat("  dropped: ", paste(info$SNP[!keep], collapse = ", "), "\n", sep = "")
  }

  list(df      = df[keep, , drop = FALSE],
       rho     = rho_aligned,
       sign    = s[keep],
       dropped = info$SNP[!keep])
}


## --- in the loop --------------------------------------------------------------
if (FALSE) {

  source("check_ld_alignment.R")
  source("align_rho.R")

  frq <- read_plink_frq("ref_panel.frq")        # once, outside the loop

  ## inside the per-target loop, immediately after building calc.rho:
  a <- align_rho(df, calc.rho, frq = frq)

  ## from here use a$df and a$rho TOGETHER. Using the original df again would
  ## reintroduce the order problem.
  res <- MendelianRandomization::mr_ivw(
    MendelianRandomization::mr_input(
      bx = a$df$beta.exposure, bxse = a$df$se.exposure,
      by = a$df$beta.outcome,  byse = a$df$se.outcome,
      correlation = a$rho),
    model = "random")

  ## Record a$dropped per target: the SNP counts in the supplement change
  ## wherever palindromic SNPs could not be resolved.
}
