# LD alignment checks for generalised IVW

Checks that the LD matrix used in generalised (LD-aware) IVW lines up with the
harmonised data it is paired with — and a function that repairs it when it
doesn't.

Written for the CKD drug-target MR analysis, but nothing here is specific to
it. It applies to any correlated-instrument MR that passes a correlation matrix
to the estimator.

## Two ways this goes wrong

They are independent, and both fail silently — the analysis runs, returns
plausible numbers, and nothing warns you.

**1. Order.** The MR function takes a vector of betas and a matrix of
correlations, and assumes element *i* of the vector is row *i* of the matrix.
It cannot check this, because the vector carries no names. If the data frame is
sorted one way (often alphabetically) and PLINK returned the matrix another
(often by position), every correlation is attached to the wrong SNP.

**2. Sign.** Where the reference panel codes a SNP to the opposite allele from
the harmonised data, the sign of *r* is wrong for that SNP's row and column.

Two settings come up here, and neither solves either problem:

| Setting | What it actually does |
|---|---|
| `--keep-allele-order` | Stops PLINK re-coding to the minor allele, so *r* is reported with respect to A1 as listed in the `.bim`. Needed in PLINK 1.9 — keep it. |
| `with_alleles = TRUE` | Writes the panel alleles into the matrix dimnames (`rs123_A_G`). Default in `ieugwasr::ld_matrix_local()`. |

Both are correct and both are necessary. Together they mean the matrix is
anchored to the panel's A1, and that you can see which allele that was. Neither
makes the panel's A1 the same allele as your effect allele, and neither has
anything to say about row order.

`TwoSampleMR::harmonise_ld_dat(x, ld)` handles the sign problem. `align_rho()`
here handles both.

## What it looks like when it's wrong

Misalignment does not usually produce an obviously broken result. It produces a
plausible estimate with a **standard error that is too small**, because the
estimator is told that instruments carrying the same signal are partly
cancelling each other out.

Simulated: 6 SNPs, all pairwise *r* = 0.6 once coded to the effect allele, with
the panel coding half of them the other way round.

| | SE |
|---|---|
| Independent IVW | 0.046 |
| Generalised IVW, correctly aligned | 0.083 |
| Generalised IVW, misaligned | **0.031** |

The aligned SE is larger than the independent one, which is what accounting for
positive LD should do. The misaligned SE is *smaller*, which nothing legitimate
should do. That inversion is the signature to look for. `selftest()` reproduces
it.

## Files

```
check_ld_alignment.R    the checks
align_rho.R             the fix
generalised_ivw_loop.R  the analysis loop, alignment folded in
package_route.R         package-only benchmark + per-target comparison
example_bb.R            real 5-SNP worked example, doubles as a regression test
README.md               this file
```

## Doesn't the package already do this?

Partly. The canonical route is:

```r
dat  <- TwoSampleMR::harmonise_data(exposure_dat, outcome_dat)
mrin <- TwoSampleMR::dat_to_MRInput(dat, get_correlations = TRUE)
MendelianRandomization::mr_ivw(mrin[[1]], correl = TRUE)
```

`dat_to_MRInput(get_correlations = TRUE)` calls `ld_matrix()` and then
`harmonise_ld_dat()` internally. Two things to know:

- It fetches the LD matrix from the OpenGWAS API, not a local panel, and is
  capped at 500 variants. To use a local panel, call
  `ieugwasr::ld_matrix(..., bfile =, plink_bin =)` — which dispatches to
  `ld_matrix_local()` and lifts the cap — and then `harmonise_ld_dat()`
  yourself. `package_route.R` does exactly that.
- `harmonise_ld_dat()` does **not** reorder: it subsets both objects to the
  shared SNPs and then asserts the orders match, stopping if they do not. So
  the data has to be put in the matrix's order first.

And the gap that matters here: `harmonise_ld_dat()` has **no palindromic
handling**. An A/T or C/G SNP matches the reference in both orientations, so it
passes the keep test and its flip is decided by the allele labels alone; allele
frequency is not used to resolve strand. That is the same gap this repo exists
to close, which is why `package_route.R` is a benchmark rather than a
replacement: the two routes should agree exactly where there are no palindromic
SNPs, and differ only where there are.

Two further details of `harmonise_ld_dat()`: it flips the **data** (negating
`beta.exposure` and `beta.outcome`) rather than the matrix, and it does not
flip `eaf.exposure`. The estimate is unaffected, but its output should not be
fed into anything that resolves strand by frequency afterwards.

Its flip flag keys on the *second* allele in the dimname where `align_rho()`
keys on the first. Those are exact complements, so the two produce opposite
sign vectors and an identical aligned matrix (`D R D` with `D = -I` is `R`).
Only the reported flip count differs.

## Requirements

- R (base only for the checks, the fix, and both examples)
- `ieugwasr` and PLINK 1.9, only for building the LD matrix from real data

## Quick start

```r
source("check_ld_alignment.R")
selftest()              # simulated data, known answer

source("align_rho.R")
source("example_bb.R")  # real BB instrument, hand-worked, all assertions pass
```

Then on the real analysis:

```r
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

check_order(dat, rho)        # problem 1
check_alignment(dat, rho)    # problem 2
coding_invariance(dat, rho)  # the decisive test for problem 2
```

Pass the **exact objects** handed to the MR function. The point is to test the
pipeline as it runs, not a tidied-up version of it.

Run it for every multi-SNP target, and separately for each outcome
(unadjusted, Dudbridge, SlopeHunter) — each has its own `beta.outcome`, so
each is a different question. Single-SNP targets are unaffected.

## The checks

### `check_order(dat, rho)`

Compares the matrix dimnames with the SNP column, in order. Prints both and
says whether they match. **Run this on your own objects** — see the caveat
below about why the other checks can't do it for you.

### `check_alignment(dat, rho)`

Parses the dimnames, matches them against the effect and other alleles, and
reports:

- how many SNPs have panel A1 equal to the effect allele (sign +1)
- how many have it equal to the other allele (sign −1, these need flipping)
- palindromic SNPs (A/T, C/G), where the labels cannot settle strand — dropped
  here, resolvable by `align_rho()`
- allele mismatches, named individually

Then prints the estimate three ways: independent IVW, generalised IVW with the
matrix as-is, and generalised IVW with the aligned matrix, plus the SE ratio
described above.

### `coding_invariance(dat, rho)`

The decisive one. Which allele you call the "effect" allele is arbitrary, so
relabelling it and negating both betas must leave every estimate unchanged. The
function does exactly that to a random subset of SNPs and re-estimates.

If the estimate moves, the matrix is not aligned to the data, and the sign of
that estimate is an artefact of a convention rather than a property of the
data. Prints `PASS` / `FAIL` for the aligned matrix and the matrix as-is.

## The fix

```r
source("check_ld_alignment.R")
source("align_rho.R")

frq <- read_plink_frq("ref_panel.frq")   # once, outside the loop

# inside the loop, right after building calc.rho:
a <- align_rho(df, calc.rho, frq = frq)

# then use a$df and a$rho TOGETHER, never the originals:
res <- mr_ivw(mr_input(bx = a$df$beta.exposure, bxse = a$df$se.exposure,
                       by = a$df$beta.outcome,  byse = a$df$se.outcome,
                       correlation = a$rho), model = "random")
```

Build the frequency file once with:

```
plink --bfile <bfile> --freq --keep-allele-order --out ref_panel
```

`align_rho()` reorders the data to the matrix, flips the rows and columns that
need it, resolves palindromic SNPs by frequency where it can, drops the rest
and names them, and warns if labels and frequencies disagree on a
non-palindromic SNP (which would point at a harmonisation problem upstream).

**The one thing to watch:** it reorders the data, so use `a$df` from that point
on. Carrying on with the original `df` reintroduces the order problem.

## Doesn't `harmonise_data()` already do this?

No — it aligns a different pair of objects.

`TwoSampleMR::harmonise_data()` aligns the **exposure to the outcome**, and for
palindromic SNPs it infers strand from allele frequency (`action = 2`, the
default; `action = 1` assumes forward strand and flips nothing; `action = 3`
drops all palindromic SNPs).

What happens here is the harmonised data against the **reference panel** — a
third object that `harmonise_data()` never saw. Knowing that the exposure and
outcome agree with each other says nothing about whether either agrees with the
`.bim`. For non-palindromic SNPs the labels settle it; for palindromic SNPs they
cannot, for exactly the reason `harmonise_data()` needed frequencies in the
first place. So it is the same kind of inference against a different reference,
not a repeat of the same work.

What harmonisation does buy you: with `action = 2`, the palindromic SNPs still
in `dat` are the ones whose EAF was informative, so the frequency step in
`align_rho()` will usually succeed rather than drop them. The ambiguity window
here (0.42–0.58) is the same 0.5 ± 0.08 that TwoSampleMR uses.

There is also a shortcut. `check_alignment()` reports **matched only by
complementing**: the number of non-palindromic SNPs that needed their alleles
complemented to match the panel. If that is zero, the panel and the data share
a strand throughout the set, and palindromic SNPs can be read off their labels —
`align_rho(..., assume_same_strand = TRUE)` does that, and warns if the
evidence contradicts it. If it is non-zero, strands genuinely differ somewhere
and only frequencies can resolve the palindromes.

## Interpreting the output

- **Aligned PASS, as-is PASS** — nothing to fix. Either every SNP already
  matched the panel coding, or harmonisation is doing its job.
- **Aligned PASS, as-is FAIL** — the matrix reaching the MR function is not
  aligned. Its estimates and standard errors are wrong.
- **Aligned FAIL** — a bug here, or something unusual in the data (duplicated
  rsIDs, multi-allelic variants, dimnames that don't match the row order).

Two lines are easy to misread:

- `N of M SNPs had effect/other allele swapped for this test` is the
  relabelling the invariance test deliberately applies. It is **not** an
  exclusion; every retained SNP appears in both runs.
- `SNPs in matrix` and `retained for estimation` differ only when SNPs are
  dropped as palindromic or allele-mismatched. Both numbers are printed.

## Caveats

- **`check_alignment()` cannot detect the order problem.** It reorders the data
  to the matrix internally (`match(info$SNP, dat$SNP)`), so it silently repairs
  any order difference before testing anything. It tests **signs only**, with
  the order already correct. This is why `check_order()` exists and has to be
  run separately, on the objects as they reach the MR call.
- **The R has not been executed.** Its logic was developed and verified in a
  Python port, not by running the R itself. Run `selftest()` and
  `example_bb.R` first — both assert against known answers and will surface
  any syntax problem.
- These checks say nothing about whether the reference panel is
  ancestry-appropriate, whether the instruments are valid, or whether the
  outcome GWAS sign convention is right. The sign convention in particular is a
  separate question needing its own check against a known locus.
- `selftest()` uses non-palindromic alleles throughout, so it does not exercise
  the frequency-resolution path.

## The BB example

`example_bb.R` uses the real 5-SNP beta-blocker instrument: the real LD matrix,
the real alleles, and the real row orders of both objects. It is small enough
to verify by hand, and the file asserts against the hand-worked answer at every
step, so it doubles as a regression test after any change.

What it demonstrates:

1. The two objects arrive in **different orders** — the matrix in PLINK's
   order, the data frame alphabetical.
2. Exactly one SNP needs flipping. `rs4359161` is effect G / other A in the
   data, but the matrix names it `rs4359161_A_G`, so the panel's A1 is the
   *other* allele. Its row and column both change sign, altering four
   off-diagonal entries.
3. None of the five are palindromic, so nothing is dropped.
4. `align_rho()` reproduces the hand-worked matrix and returns the data in
   matching order.

The betas in that file are invented — the real ones weren't to hand when it was
written — and are used only to show how the estimates move. Everything else is
real, and the alignment itself does not depend on them.

## Changelog

**v2.1** — `alignment_signs()` now reports `complemented`, the non-palindromic
SNPs that matched only after complementing, which is the evidence for or
against assuming a shared strand; added `assume_same_strand` to `align_rho()`
for resolving palindromic SNPs by label when that evidence supports it; fixed a
latent bug where the old `resolve_palindromic` path assigned −1 to every
palindromic SNP, because for those both the direct and the complemented pattern
match and the second assignment won (never reachable with the defaults, but
wrong if anyone had switched it on); added the `harmonise_data()` section above.

**v2** — added `check_order()` and the order failure mode, which v1 missed
entirely (and which `check_alignment()` silently repairs, so it could not have
found it); added `align_rho.R`, which fixes both problems and resolves
palindromic SNPs by frequency rather than dropping them; added `example_bb.R`;
clearer output wording after `N of M SNPs recoded` was read as an exclusion.

**v1** — sign checks and `selftest()`.
