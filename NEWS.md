# bayesCT 0.99.4

## Breaking changes

* Time-to-event (survival) outcomes have been removed: `survivalBACT()`,
  `survival_analysis()`, `survival_outcome()`, `historical_survival()`,
  `gamma_prior()`, `data_survival()`, `pw_exp_sim()`, `pw_exp_impute()` and the
  `survivaldata` dataset. Adaptive designs for time-to-event outcomes are
  available in the goldilocks package.
* For one-arm trials, `delta` (`h0`) is now the absolute performance goal in
  both the simulation and the analysis functions. One-arm binomial designs
  require `0 < delta < 1`.
* `simulate()` now computes the type I error with the true treatment parameter
  on the boundary of the null hypothesis, keeping the rest of the design, and
  counts trials that stop for futility as failures, as for the power.
* `normalBACT()` now accepts zero and negative means.

## Bug fixes

* `normalBACT()` and `normal_analysis()` passed the total sample size, instead
  of the sample size of each arm, to `bdpnormal()`. The posteriors were too
  narrow and the type I error was inflated.
* `normalBACT()` and `normal_analysis()` imputed outcomes with the standard
  deviation of the posterior mean instead of the standard deviation of the
  outcome.
* `binomial_analysis()` and `normal_analysis()` no longer fail for one-arm data.
* `normal_analysis()` based `stop_futility` on the predictive probability of
  success with the enrolled subjects instead of the maximum sample size.
* `binomial_analysis()` and `normal_analysis()` now enroll each arm up to
  `N_max_treatment` and `N_max_control` in an interim analysis. Previously they
  failed or used too many subjects. The maximum can be given for one arm only.
* `binomialBACT()` and `binomial_analysis()` compared `delta` with the
  difference from the historical controls, instead of the proportion of events,
  if historical control data were given for a one-arm trial. The historical
  control data are now left out of a one-arm trial, with a warning, also in
  `normalBACT()` and `normal_analysis()`.
* `binomial_analysis()` and `normal_analysis()` now stop with an error if
  `treatment` or `complete` is not a vector of 0 and 1 with the length of
  `outcome`. Previously a shorter vector was repeated to fit.
* `binomial_analysis()` and `normal_analysis()` now read a factor with levels 0
  and 1 by its values. Previously it was read by its codes: only the control arm
  was analyzed, as a one-arm trial, if `treatment` was a factor, and all subjects
  were taken as complete if `complete` was a factor.
* `binomial_analysis()` and `normal_analysis()` now stop with a clear error if
  an arm has too few subjects with complete data (none for binomial and fewer
  than two for normal outcomes), even if historical data are given for the arm.
* `binomialBACT()` and `normalBACT()` no longer count subjects lost to follow-up
  in the predictive probabilities at an interim look, as the final analysis
  excludes them.
* `binomialBACT()` and `normalBACT()` now skip an interim look, with a warning,
  if an arm has too few subjects with complete data, instead of failing.
* `enrollment()` now changes the rate on the day after the knot, instead of one
  day later.
* The error message of `randomization()` for an invalid block size is corrected.
* The documentation now gives `alternative = "two-sided"`, the value the
  functions accept.
* The documentation now describes `N_treatment` and `N_control` as the number
  of subjects with a complete outcome, not the number enrolled.

## Other changes

* `binomial_analysis()`, `normal_analysis()`, `data_binomial()` and
  `data_normal()` have a new argument `loss_to_fu` for the subjects lost to
  follow-up, who are left out of the predictions at an interim analysis. If it
  is not given, the outcomes of all subjects with `complete = 0` are imputed, as
  before.
* `analysis()` now stops with an error for an unknown `type` instead of
  returning `NULL`, and `simulate()` stops with an error when the input has
  neither `p_treatment` nor `mu_treatment`.
* `normalBACT()` now checks `mu_control` and `sd_control`.
* Error messages for one-arm binomial designs and for null boundaries outside
  (0, 1) now name `delta`, the input set with `hypothesis()`.
* Requires bayesDP 1.3.8 or later.
* New vignette for linear regression models with `bayesDP::bdplm()`, and
  updated vignettes.
* New maintainer email address.
