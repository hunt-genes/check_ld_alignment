# LD alignment checks for generalised IVW

Three checks on whether the LD matrix used in generalised (LD-aware) IVW is
aligned to the effect alleles in the harmonised data.

Written for the CKD drug-target MR analysis, but nothing in it is specific to
that project — it applies to any correlated-instrument MR that passes a
correlation matrix to the MR estimator.

## The problem

Generalised IVW needs the correlation between instruments **as they are coded
in the harmonised data**. PLINK reports correlations as the variants are coded
in the reference panel. These are not the same thing, and the mismatch is
silent: the analysis runs, returns plausible numbers, and nothing warns you.

Two settings get raised in this context, and neither solves it:

| Setting | What it actually does |
|---|---|
| `--keep-allele-order` | Stops PLINK re-coding to the minor allele, so *r* is reported with respect to A1 as listed in the `.bim`. Needed in PLINK 1.9 — keep it. |
| `with_alleles = TRUE` | Writes the panel alleles into the matrix dimnames (`rs123_A_G`). Default in `ieugwasr::ld_matrix_local()`. |

Both are correct and both are necessary. Together they mean the matrix is
anchored to the panel's A1, and that you can see which allele that was. Neither
makes the panel's A1 the same allele as the effect allele in your data.

Where the panel codes a SNP to the opposite allele, that SNP's **row and
column** of the matrix must be multiplied by −1 before use. The dimnames carry
the information needed to do this. They do not do it.

`TwoSampleMR::harmonise_ld_dat(x, ld)` does do it. If it is in your pipeline,
these checks should pass. If the matrix goes straight from `ld_matrix_local()`
into `MendelianRandomization::mr_ivw(..., correlation = ld)`, they probably
will not.

## What goes wrong

Getting this wrong does not usually produce an obviously broken result. It
produces a plausible estimate with a **standard error that is too small**,
because the estimator is told that instruments carrying the same signal are
partly cancelling each other out.

Simulated: 6 SNPs, all pairwise *r* = 0.6 once coded to the effect allele, with
the reference panel coding half of them the other way round.

| | SE |
|---|---|
| Independent IVW | 0.046 |
| Generalised IVW, correctly aligned | 0.083 |
| Generalised IVW, misaligned | **0.031** |

The aligned SE is larger than the independent one, which is what accounting for
positive LD should do. The misaligned SE is *smaller* than the independent one,
which nothing legitimate should do. That inversion is the signature to look for,
and `selftest()` reproduces it.

## Requirements

- R (base only for the checks and the self-test)
- `ieugwasr` and PLINK 1.9, only for building the LD matrix from real data

## Quick start

Confirm the script runs and behaves on data where the answer is known:

```r
source("check_ld_alignment.R")
selftest()
```

Then run it on the real analysis:

```r
source("check_ld_alignment.R")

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
  variants     = dat$SNP,
  bfile        = bfile,
  plink_bin    = plink_bin,
  with_alleles = TRUE
)

check_alignment(dat, ld, label = "NPC1L1 / CKD")
coding_invariance(dat, ld)
```

Pass the **exact objects** handed to the MR function. The point is to test the
pipeline as it runs, not a tidied-up version of it.

Run it for every multi-SNP target, and separately for the unadjusted, Dudbridge
and SlopeHunter outcomes — each is a different `beta.outcome`, so each is a
different alignment question.

## The three checks

### 1. The SE smell test

Needs no PLINK and no alignment work. With positively correlated instruments,
accounting for LD must *widen* the interval. A generalised SE smaller than the
independent IVW SE is a red flag.

Reported automatically by `check_alignment()` as a ratio, with a warning when
the generalised SE is smaller and the mean off-diagonal correlation is positive.

Suggestive, not conclusive: a mixture of positive and negative LD can in
principle narrow things legitimately.

### 2. The allele audit

`check_alignment()` parses the dimnames, matches them against the effect and
other alleles, and reports:

- how many SNPs have panel A1 equal to the effect allele (sign +1)
- how many have it equal to the other allele (sign −1, these need flipping)
- palindromic SNPs (A/T, C/G), where the labels cannot settle strand and the
  sign is not identifiable from allele codes alone — these are dropped
- allele mismatches, named individually

It then prints the estimate three ways: independent IVW, generalised IVW with
the matrix as-is, and generalised IVW with the aligned matrix. If rows two and
three differ, alignment changes the answer.

### 3. The coding-invariance test

The decisive one. `coding_invariance()` flips the effect and other allele of a
random subset of SNPs, negates both betas accordingly, re-aligns and
re-estimates.

Which allele you call the "effect" allele is arbitrary. A correctly aligned
pipeline therefore returns an **identical** estimate. If the estimate moves, the
matrix is not aligned to the data, and no further diagnosis is needed.

Prints `PASS` / `FAIL` for the aligned matrix and the matrix as-is.

## Interpreting the output

- **Aligned PASS, as-is PASS** — nothing to fix. Either every SNP already
  matched the panel coding, or the harmonisation step is doing its job.
- **Aligned PASS, as-is FAIL** — the matrix being passed to the MR function is
  not aligned. Estimates and standard errors from it are wrong. Use the aligned
  matrix, or route the data through `harmonise_ld_dat()`.
- **Aligned FAIL** — a bug in the script or something unusual in the data
  (duplicated rsIDs, multi-allelic variants, an LD matrix whose row order does
  not match its dimnames). Worth looking at before trusting anything else.

Palindromic SNPs are dropped rather than guessed at. If many are being dropped
for a given target, the instrument set may need rebuilding with allele
frequencies used to resolve strand.

## Caveats

- The R script has **not been executed** — its logic was developed and verified
  in a Python port, not by running the R itself. Run `selftest()` first; it will
  surface any syntax problems on data where the expected answer is known.
- The checks test alignment between the LD matrix and the harmonised data. They
  say nothing about whether the reference panel is ancestry-appropriate, whether
  the instruments are valid, or whether the outcome GWAS sign convention is
  right. The sign convention in particular is a separate question and needs its
  own check against a known locus.
- `selftest()` uses non-palindromic alleles throughout, so it does not exercise
  the palindromic-SNP path.

## Files

```
check_ld_alignment.R   the checks, plus selftest()
README.md              this file
```
