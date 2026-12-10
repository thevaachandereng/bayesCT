# Release bayesCT 0.99.4 without survival — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A CRAN-ready bayesCT 0.99.4 with binomial and normal outcomes only, all survival code preserved on a `survival` branch.

**Architecture:** Commit the pending reviewed fixes and vignettes first, snapshot that point as branch `survival`, then remove every survival file, export, import, doc and test on the release branch, then do release prep (version, maintainer, NEWS, cran-comments). Every commit is shown to the author and made only after an explicit yes.

**Tech Stack:** R (>= 4.x), testthat 3, pkgload, roxygen-style hand-edited Rd, bayesDP 1.3.8, knitr/rmarkdown vignettes.

**Spec:** `docs/superpowers/specs/2026-12-11-release-without-survival-design.md`

## Global Constraints

- No `git commit` without the author's explicit approval of that commit (show `git diff --stat` + message first).
- Author's R style: `<-`; 2-space indent; `if (` with space; one argument per line with aligned `=`; aligned `<-` blocks; short `# Comment` lines; `stopifnot()`; `%>%`; roxygen `@param x type. Desc.`; tests as top-level `input <- list(...)` + `context("")` + `test_that()`.
- Hand-edit `man/*.Rd` and `NAMESPACE` to mirror roxygen; never run `roxygen2::roxygenise()` on the repo (RoxygenNote 7.1.0).
- `bayesDP (>= 1.3.8)` in Imports.
- Version `0.99.4`. Maintainer email `thevaasiinen@gmail.com`.
- R commands: `R_LIBS=$S/rlib Rscript ...` with `S=/private/tmp/claude-501/s/307618151715/scratchpad`. Tests: `pkgload::load_all('.', quiet = TRUE)` then `testthat::test_dir('tests/testthat', load_package = 'none')`.

## Review Focus

1. A user passes old survival input (`hazard_treatment`) to `simulate()` → clear error naming `p_treatment`/`mu_treatment`, not an empty-list crash. (Task 4 test)
2. `analysis(type = "survival")` or any unknown type → clear error naming the valid types, not a silent `NULL`. (Task 4 test)
3. Single-arm binomial piped with default `delta = 0` → error mentioning `h0` (existing test in `test_simulate.R`; keep it).
4. A null-run trial that stops for futility but has final post prob above `prob_ha` → not counted in `type1_error`. (Task 1 test)
5. Built tarball contains no survival symbol, dataset or vignette, and no `.claude/` copies. (Task 4 grep + Task 5 check)

---

### Task 0: Rebuild the scratch R library

**Files:** none in the repo.

- [ ] **Step 1:** `git clone --depth 1 https://github.com/cran/bayesDP $S/src/bayesDP-cran`; install `RcppArmadillo`, `MCMCpack`, `testthat`, `pkgload`, `knitr`, `rmarkdown` into `$S/rlib` from https://cloud.r-project.org.
- [ ] **Step 2:** Build bayesDP with the FLIBS override: write `FLIBS = -L/Library/Frameworks/R.framework/Resources/lib -lgfortran -lquadmath` to `$S/Makevars.scratch`, run `R_MAKEVARS_USER=$S/Makevars.scratch R_LIBS=$S/rlib R CMD INSTALL -l $S/rlib $S/src/bayesDP-cran`.
- [ ] **Step 3:** Run the current suite. Expected: 49 blocks, 0 failures (baseline of the uncommitted tree).

### Task 1: Finish and commit the non-survival fixes

**Files:**
- Modify: `R/simulate.R:46,120-125`, `man/simulate.Rd`
- Modify: `DESCRIPTION` (Suggests: `testthat (>= 3.1.7)`)
- Modify: `R/normal.R:80-84` (method doc) and every `man/*.Rd` whose `\item{method}` inherits it (`grep -l "item{method}" man/*.Rd`, survival pages included so the `survival` branch stays consistent)
- Modify: `R/wrapper.R:103-108`, `man/hypothesis.Rd` (`"less"` sign sentence)
- Modify: `R/binomial.R:15-18` and binomial_analysis roxygen block (~line 693), matching Rd items
- Test: `tests/testthat/test_simulate.R`, `tests/testthat/test_normalBACT.R`

**Interfaces:** Produces `simulate()` whose `type1_error = mean(stop_futility == 0 & post_prob_accept_alternative > prob_of_accepting_alternative)` over the null runs.

- [ ] **Step 1: Write the failing test** in `test_simulate.R`:

```r
context("")
test_that("The type I error uses the same rule as power", {
  local_mocked_bindings(
    binomialBACT = function(...) {
      list(post_prob_accept_alternative  = 0.99,
           N_enrolled                    = 50,
           stop_expected_success         = 0,
           stop_futility                 = 1,
           est_final                     = 0.3,
           interim_look                  = 50,
           N_max                         = 100,
           prob_of_accepting_alternative = 0.95)
    },
    .package = "bayesCT")
  out <- simulate(input5, no_of_sim = 2)
  expect_equal(out$power$power, c(0, 0))
  expect_equal(out$type1_error, 0)
})
```

- [ ] **Step 2:** Run it. Expected: FAIL, `type1_error` is 1.
- [ ] **Step 3:** In `simulate()`, replace the unused `expect_success_t1` with `stop_futility_t1` (`map_dbl(c("stop_futility"))`) and compute `type1_error` with the rule above.
- [ ] **Step 4:** Run it. Expected: PASS.
- [ ] **Step 5:** Widen thin margins in `test_normalBACT.R`: the interim expected-success check uses `input2$h0 <- 8.5` (was 9); `input3` uses `h0 = -2.5` (was -2). Run the file 20 times with seeds 1–20 in a scratch loop. Expected: 0 failures.
- [ ] **Step 6:** Doc fixes, R and Rd together:
  - `simulate()` `@return`: item name `stop_expect_success` (the returned name).
  - `normalBACT` `@param method`: default is `"fixed"` (estimates alpha once); `"mc"` re-estimates per Monte Carlo iteration; link `bdpnormal`.
  - `hypothesis()` `@param delta`: add "For two-arm designs with \code{alternative = "less"}, the test is effect < -delta."
  - binomialBACT `@param h0`: "Default is \code{h0 = 0}, which is valid only for two-arm designs."
  - binomial_analysis: add `@param p_treatment numeric. Not used; kept for backward compatibility.` before its `@inheritParams`.
- [ ] **Step 7:** `DESCRIPTION` Suggests `testthat (>= 3.1.7)`.
- [ ] **Step 8:** Full suite. Expected: 50 blocks, 0 failures, 0 warnings.
- [ ] **Step 9: Commit (after author approval)** — all of `R/ man/ tests/ DESCRIPTION`:

```
Fix statistical bugs in trial simulation and analysis
```
(body: per-arm N and imputation SD for normal; survival dropout, interim records, imputation draws; pw_exp_impute; single-arm h0 benchmark; simulate() null boundary and single rejection rule; single-arm *_analysis crashes; bayesDP >= 1.3.8; testthat >= 3.1.7; doc fixes. Trailer `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.)

### Task 2: Commit the vignettes

**Files:** `vignettes/bayesCT.Rmd`, `binomial.Rmd`, `normal.Rmd`, `time-to-event.Rmd`, `linear-model.Rmd` (new).

- [ ] **Step 1:** Install the working tree into `$S/rlib` from a clean copy (no `.claude/`), knit all five with `rmarkdown::render(..., output_format = "rmarkdown::html_vignette", output_dir = "$S/knit")`. Expected: 5 renders, no errors.
- [ ] **Step 2: Commit (after author approval):** `Refresh vignettes and add linear model vignette`.

### Task 3: Snapshot survival

- [ ] **Step 1:** `git branch survival` (no checkout). Verify `git log -1 --format=%h survival` equals `HEAD`.

### Task 4: Remove survival outcomes

**Files:**
- Delete: `R/survival.R`, `R/pw_exp.R`, `R/survivaldata.R`, `data/survivaldata.rda`, `vignettes/time-to-event.Rmd`
- Delete: `man/survivalBACT.Rd`, `survival_analysis.Rd`, `survival_outcome.Rd`, `historical_survival.Rd`, `gamma_prior.Rd`, `data_survival.Rd`, `pw_exp_sim.Rd`, `pw_exp_impute.Rd`, `survivaldata.Rd`
- Delete: `tests/testthat/test_survivalBACT.R`, `test_survivalinput.R`, `test_historical_survival.R`, `test_pw_exp.R`
- Modify: `NAMESPACE` (drop the 8 exports, `importFrom(bayesDP,bdpsurvival)`, `importFrom(survival,Surv)`)
- Modify: `R/analysis.R`, `man/analysis.Rd`; `R/simulate.R`, `man/simulate.Rd`; `R/wrapper.R`, `man/hypothesis.Rd`; `DESCRIPTION` (Description text; drop `survival` from Imports)
- Modify: `tests/testthat/test_simulate.R` (drop `input3`, `input4` and every expectation using them)
- Modify: `vignettes/bayesCT.Rmd` (lines 46, 52, 127, 143, 155, 159, 173, 185, 187, 192, 220, 221), `vignettes/linear-model.Rmd:143`, `README.Rmd:32`, `README.md:25-28`

**Interfaces:**
- `analysis(input, type = "binomial", ...)`: `type` in `c("binomial", "normal")`; otherwise `stop("type must be \"binomial\" or \"normal\"!")`.
- `simulate(input, ...)`: if neither `p_treatment` nor `mu_treatment` is in `input`, `stop("input must contain p_treatment (binomial) or mu_treatment (normal)!")`. `null_scenario()` keeps only binomial and normal branches.

- [ ] **Step 1: Write the failing tests** in `test_simulate.R`:

```r
context("")
test_that("Only binomial and normal outcomes are supported", {
  expect_error(simulate(list(hazard_treatment = 0.1, N_total = 100,
                             EndofStudy = 30), no_of_sim = 1), "p_treatment")
  expect_error(analysis(list(), type = "survival"), "binomial")
})
```

- [ ] **Step 2:** Run. Expected: FAIL (survival still dispatches).
- [ ] **Step 3:** Delete the listed files with `git rm`; edit `NAMESPACE`, `analysis()`, `simulate()`/`null_scenario()` and their roxygen/Rd to the interfaces above; drop `bdpsurvival` from `R/analysis.R` `@importFrom`.
- [ ] **Step 4:** Edit text: `hypothesis()` delta doc (drop the time-to-event clause), `simulate()` `@param input`/`@details` (binomial and normal only), DESCRIPTION Description ("binomial and continuous data types"), README.Rmd/README.md ("Currently, it supports Gaussian and binomial outcomes. For time-to-event adaptive designs, see the goldilocks package."), `bayesCT.Rmd` (remove survival clauses and the time-to-event vignette link; add the same goldilocks sentence in the introduction), `linear-model.Rmd:143` ("Unlike the binomial and normal outcomes, ...").
- [ ] **Step 5:** Run the new tests and the full suite. Expected: PASS; 0 failures.
- [ ] **Step 6:** Leftover check: `grep -rniE "survival|hazard|pw_exp|time-to-event|gamma_prior|Surv\(" R man tests vignettes/*.Rmd DESCRIPTION NAMESPACE README.Rmd README.md`. Expected hits only: the goldilocks sentences, and `bdpsurvival` nowhere.
- [ ] **Step 7:** Reinstall into `$S/rlib` from a clean copy; knit the 4 remaining vignettes. Expected: 4 renders, no errors.
- [ ] **Step 8: Commit (after author approval):** `Remove survival outcomes` (body: what was removed, where it lives (`survival` branch), goldilocks pointer).

### Task 5: Release prep and CRAN check

**Files:**
- Modify: `DESCRIPTION` (`Version: 0.99.4`; Thevaa Chandereng `email = "thevaasiinen@gmail.com"`)
- Create: `NEWS.md`, `cran-comments.md`
- Modify: `.Rbuildignore` (add `^cran-comments\.md$`, `^\.claude$`)
- Add: `docs/superpowers/specs/2026-12-11-release-without-survival-design.md`, this plan (`^docs$` already build-ignored)

- [ ] **Step 1:** `NEWS.md` `# bayesCT 0.99.4` with sections: *Breaking changes* (survival outcomes removed, kept on the `survival` branch, see goldilocks; single-arm `delta`/`h0` is now an absolute performance goal; single-arm binomial needs 0 < h0 < 1; `simulate()` type I error is computed at the null boundary with the same rule as power; `normalBACT()` accepts any real mean), *Bug fixes* (normal per-arm N and imputation SD; single-arm `*_analysis()` crashes; `"two-sided"` docs), *Other* (requires bayesDP >= 1.3.8; new linear-model vignette).
- [ ] **Step 2:** `cran-comments.md`: resubmission of a package archived on 2025-04-01 because the maintainer address was undeliverable; maintainer email now `thevaasiinen@gmail.com`; check environments and results from Step 3.
- [ ] **Step 3:** Clean copy (`git ls-files -co --exclude-standard`, excluding `.claude/`) → `R CMD build` → `_R_CHECK_FORCE_SUGGESTS_=false R CMD check --as-cran --no-manual`. Expected: 0 ERROR, 0 WARNING; NOTEs limited to new submission / archived package / maintainer change (and offline URL checks).
- [ ] **Step 4:** Grep the built tarball listing for `survival|pw_exp|time-to-event|\.claude`. Expected: no hits.
- [ ] **Step 5: Commit (after author approval):** `Prepare bayesCT 0.99.4 for CRAN resubmission`.
