context("")
test_that("The binomial_outcome are", {
  expect_equal(normal_outcome(mu_control = 0.91, mu_treatment = 0.88,
                              sd_control = 0.05, sd_treatment = 0.07)$sd_control, 0.05)
  expect_equal(normal_outcome(mu_control = 3.8, mu_treatment = 3.3,
                              sd_control = 1.2, sd_treatment = 1.6)$mu_control, 3.8)
})

context("")
test_that("The historical_normal are", {
  expect_equal(historical_normal(mu0_treatment = 15, sd0_treatment = 2, N0_treatment = 10,
                                 mu0_control = 17, sd0_control = 3, N0_control = 20,
                                 discount_function = "weibull", alpha_max = 1,
                                 fix_alpha = "FALSE", weibull_scale = 0.135, weibull_shape = 3,
                                 method = "mc")$sd0_control, 3)
  expect_equal(historical_normal(mu0_treatment = 15, sd0_treatment = 2, N0_treatment = 10,
                                 mu0_control = 17, sd0_control = 3, N0_control = 20)$discount_function, "identity")
})


context("")
test_that("The data binomial are", {
  expect_equal(data_normal(treatment = normaldata$treatment,
                           outcome   = normaldata$outcome,
                           complete  = normaldata$complete)$outcome,
               normaldata$outcome)
})


input_analysis <- list(treatment = c(rep(1, 50), rep(0, 150)),
                       outcome   = c(10 + 2 * scale(1:50), 9 + 2 * scale(1:150)),
                       N_impute  = 5)

context("")
test_that("The normal_analysis effect posterior SD is the conjugate value", {
  set.seed(600)
  # Arm means differ by 1 and both arm SDs are 2
  sd_conj <- sqrt(2^2 / 50 + 2^2 / 150)
  input_analysis$h0 <- 1 - sd_conj
  out <- suppressMessages(do.call(normal_analysis, input_analysis))
  expect_equal(out$post_prob_accept_alternative, pnorm(1), tolerance = 0.02)
})


input_impute <- list(treatment   = rep(c(1, 0), each = 100),
                     outcome     = c(10 + 2 * scale(1:100), 9 + 2 * scale(1:100)),
                     complete    = rep(c(1, 0), 100),
                     N_impute    = 5,
                     number_mcmc = 1000)

context("")
test_that("The normal_analysis imputes outcomes with the outcome SD", {
  set.seed(700)
  sigma_t <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      sigma_t <<- c(sigma_t, list(...)$sigma_t)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  suppressMessages(do.call(normal_analysis, input_impute))
  # Complete-case fit first and the imputed datasets after
  expect_gt(mean(sigma_t[-1]) / sigma_t[1], 0.85)
})


input_single <- list(treatment   = rep(1, 100),
                     outcome     = c(10 + 2 * scale(1:100)),
                     complete    = rep(c(1, 0), 50),
                     N_impute    = 5,
                     number_mcmc = 1000)

context("")
test_that("The single-arm normal_analysis h0 is an absolute benchmark", {
  set.seed(800)
  input_single$h0 <- 9
  out <- suppressMessages(do.call(normal_analysis, input_single))
  expect_gt(out$post_prob_accept_alternative, 0.95)
  input_single$alternative <- "two-sided"
  out <- suppressMessages(do.call(normal_analysis, input_single))
  expect_gt(out$post_prob_accept_alternative, 0.95)
  input_single$h0 <- 11
  input_single$alternative <- "less"
  out <- suppressMessages(do.call(normal_analysis, input_single))
  expect_gt(out$post_prob_accept_alternative, 0.95)
  input_single$alternative <- "greater"
  out <- suppressMessages(do.call(normal_analysis, input_single))
  expect_lt(out$post_prob_accept_alternative, 0.05)
})


input_interim <- list(treatment       = c(rep(1, 25), rep(0, 15)),
                      outcome         = c(10 + 2 * scale(1:25), 9.5 + 2 * scale(1:15)),
                      N_max_treatment = 50,
                      N_max_control   = 60,
                      N_impute        = 2,
                      number_mcmc     = 1000)

context("")
test_that("The normal_analysis enrolls each arm up to its maximum", {
  set.seed(900)
  N_t <- N_c <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      N_t <<- c(N_t, list(...)$N_t)
      N_c <<- c(N_c, list(...)$N_c)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  do.call(normal_analysis, input_interim)
  # Interim fit, then expected success and futility fits by imputation
  expect_equal(N_t, c(25, 25, 50, 25, 50))
  expect_equal(N_c, c(15, 15, 60, 15, 60))
  # Only the treatment arm is still enrolling
  N_t <- N_c <- NULL
  input_interim$N_max_control <- NULL
  do.call(normal_analysis, input_interim)
  expect_equal(N_t, c(25, 25, 50, 25, 50))
  expect_equal(N_c, rep(15, 5))
  # An arm cannot be above its maximum
  input_interim$N_max_treatment <- 20
  input_interim$N_max_control   <- 60
  expect_error(do.call(normal_analysis, input_interim), "exceeds maximum")
})


input_futility <- list(treatment       = rep(c(1, 0), each = 25),
                       outcome         = c(0.4 + scale(1:25), scale(1:25)),
                       N_max_treatment = 500,
                       N_max_control   = 500,
                       N_impute        = 50,
                       number_mcmc     = 1000)

context("")
test_that("The normal_analysis futility is based on the maximum sample size", {
  set.seed(1000)
  # Success is unlikely with the enrolled subjects but likely at the maximum
  out <- do.call(normal_analysis, input_futility)
  expect_lt(out$post_prob_accept_alternative, 0.95)
  expect_equal(out$stop_expected_success, 0)
  expect_equal(out$stop_futility, 0)
  # Success is unlikely at the maximum
  input_futility$outcome <- c(scale(1:25) - 0.8, scale(1:25))
  expect_equal(do.call(normal_analysis, input_futility)$stop_futility, 1)
})
