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
* The documentation now gives `alternative = "two-sided"`, the value the
  functions accept.

## Other changes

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
