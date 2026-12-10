# Release bayesCT without survival outcomes — design

## Intent

Get bayesCT back on CRAN soon. It was archived on 2025-04-01 ("email to the
maintainer is undeliverable"); last CRAN version 0.99.3 (2020-07-01). The
survival (time-to-event) code still has open bugs (single-arm
`survival_analysis()` refit crash, median-time horizon, interim masking), and
fixing them would delay the release. Ship binomial and continuous outcomes
now; keep the survival work for a later release.

## Goals

- CRAN-ready bayesCT with binomial and normal outcomes plus the vignettes for
  them (overview, binomial, normal, linear model).
- `R CMD check --as-cran` with no ERROR or WARNING; only the expected
  new-submission NOTE.
- Include the reviewed non-survival fixes already on
  `fix/critical-review-findings`.
- Preserve all survival work, including the uncommitted survival fixes, on a
  `survival` branch.

## Non-goals

- Fixing survival. Refactoring the duplicated decision blocks. Deferred review
  findings (7, 11, 12, 18, 25, 26, 45, 56).

## Anti-goals

- Shipping any survival function or survival text in the CRAN build.
- Changing the binomial/normal API beyond what was already agreed (single-arm
  h0 as an absolute benchmark).

## Constraints

- No commit without the author's approval of that commit.
- Author's R code style; hand-edit `man/*.Rd` and `NAMESPACE` (RoxygenNote
  7.1.0; roxygen2 8.x would rewrite every Rd).
- `bayesDP (>= 1.3.8)`.

## Approaches

- **A. Remove survival from the release, keep it on a branch (chosen).**
  Smallest CRAN surface, no known-buggy code shipped. Breaks survival users of
  0.99.3 (archived 20 months, no CRAN reverse dependencies possible).
- B. Keep code in the repo, exclude it via `.Rbuildignore`. Rejected: repo and
  tarball diverge; fragile.
- C. Ship survival as experimental after fixes. Rejected: slowest; conflicts
  with "release soon".

## Design

**Branches and commits** (each commit shown for approval first):

1. Commit the pending code fixes on `fix/critical-review-findings`.
2. Commit the pending vignette work.
3. Create branch `survival` at that point (keeps survival code + fixes).
4. On `fix/critical-review-findings`: commit "Remove survival outcomes".
5. Commit release prep (version, maintainer email, NEWS, cran-comments).

**Remove (commit 4):**

- `R/survival.R`, `R/pw_exp.R`, `R/survivaldata.R`, `data/survivaldata.rda`.
- Exports `survivalBACT`, `survival_analysis`, `survival_outcome`,
  `historical_survival`, `gamma_prior`, `data_survival`, `pw_exp_sim`,
  `pw_exp_impute`; imports `bayesDP::bdpsurvival`, `survival::Surv`.
- Their 9 man pages; tests `test_survivalBACT.R`, `test_survivalinput.R`,
  `test_historical_survival.R`, `test_pw_exp.R`; survival cases in
  `test_simulate.R`.
- `vignettes/time-to-event.Rmd`.
- Survival branch of `simulate()` and the survival part of `null_scenario()`;
  `type = "survival"` in `analysis()` (unknown type gives a clear error).
- Survival text in DESCRIPTION (Description; `survival` from Imports),
  `hypothesis()` docs, `simulate()` docs, `bayesCT.Rmd`, `linear-model.Rmd`,
  README.Rmd/README.md.
- Add a one-line pointer: time-to-event adaptive designs are in the
  goldilocks package (CRAN 1.0.0). *Claude's call.*

**Non-survival fixes included (commit 1, from the reviews):**

- `simulate()`: one rejection rule — type I counts
  `stop_futility == 0 & post_prob > prob_ha`, same as power.
- `testthat (>= 3.1.7)` in Suggests (tests use `local_mocked_bindings`).
- Wider margins in the two thin `test_normalBACT.R` tests.
- Doc fixes: `simulate()` returns `stop_expect_success`; `normalBACT` method
  default is `"fixed"`; binomial h0 default note; `"less"` sign convention
  stated in `hypothesis()`.
- `binomial_analysis(p_treatment)`: documented as unused, not removed
  (non-breaking). *Claude's call.*

**Release prep (commit 5):**

- Version 0.99.4 (author's choice; NEWS flags the breaking changes: survival removed, single-arm h0 meaning).
- Maintainer email: `thevaasiinen@gmail.com` (author's choice; replaces the
  bouncing `chandereng@wisc.edu`).
- `NEWS.md`: breaking changes, bug fixes, pointer to goldilocks.
- `cran-comments.md`: resubmission of an archived package, email updated,
  check results. `.Rbuildignore` gains `^cran-comments\.md$`, `^docs$`
  (already present), `^\.claude$`.

**Verification:** full test suite; `R CMD check --as-cran` on a clean copy
(built without `.claude/`); knit the 4 vignettes; grep the build for any
leftover `survival`/`hazard`/`pw_exp` references.

## Left to the builder

Exact NEWS and cran-comments wording; small test adjustments after removal;
order of edits within each commit.
