input1 <- list(mu_treatment = 10.2, sd_treatment = 2,
               mu_control = 10, sd_control = 2,
               N_total = 1000, EndofStudy = 10,
               number_mcmc = 10000)

input2 <- list(mu_treatment = 10, sd_treatment = 2,
               N_total = 100, EndofStudy = 10,
               N_impute = 5, number_mcmc = 2000)

input3 <- list(mu_treatment = -1.5, sd_treatment = 1,
               N_total = 50, EndofStudy = 10,
               number_mcmc = 2000, h0 = -2.5)

input4 <- list(mu_treatment = 10, sd_treatment = 2,
               mu_control = 10, sd_control = 2,
               N_total = 200, EndofStudy = 10, lambda = 2,
               interim_look = 120, N_impute = 5, number_mcmc = 1000)

input5 <- list(mu_treatment = 0, sd_treatment = 1,
               mu_control = -0.5, sd_control = 1,
               N_total = 50, EndofStudy = 10,
               number_mcmc = 2000)

context("")
test_that("The normalBACT effect posterior SD is the conjugate value", {
  set.seed(300)
  out <- do.call(normalBACT, input1)
  sd_conj <- sqrt(input1$sd_treatment^2 / out$N_treatment +
                  input1$sd_control^2 / out$N_control)
  # Same seed and data, with h0 one conjugate SD below the posterior mean
  input1$h0 <- out$est_final - sd_conj
  set.seed(300)
  expect_equal(do.call(normalBACT, input1)$post_prob_accept_alternative,
               pnorm(1), tolerance = 0.03)
})

context("")
test_that("The normalBACT single-arm h0 is an absolute benchmark", {
  set.seed(400)
  input2$h0 <- 9
  expect_gt(do.call(normalBACT, input2)$post_prob_accept_alternative, 0.95)
  input2$alternative <- "two-sided"
  expect_gt(do.call(normalBACT, input2)$post_prob_accept_alternative, 0.95)
  input2$h0 <- 11
  input2$alternative <- "less"
  expect_gt(do.call(normalBACT, input2)$post_prob_accept_alternative, 0.95)
  input2$alternative <- "greater"
  expect_lt(do.call(normalBACT, input2)$post_prob_accept_alternative, 0.05)
  input2$h0 <- 8.5
  input2$interim_look <- 60
  expect_equal(do.call(normalBACT, input2)$stop_expected_success, 1)
})

context("")
test_that("The normalBACT mean can be zero or negative", {
  set.seed(500)
  out <- do.call(normalBACT, input3)
  expect_lt(out$est_final, 0)
  expect_gt(out$post_prob_accept_alternative, 0.95)
  input3$mu_treatment <- 0
  expect_error(do.call(normalBACT, input3), NA)
  input3$sd_treatment <- 0
  expect_error(do.call(normalBACT, input3))
})

context("")
test_that("The normalBACT checks the control mean and SD", {
  set.seed(600)
  expect_error(do.call(normalBACT, input5), NA)
  input5$sd_control <- 0
  expect_error(do.call(normalBACT, input5), "sd_control")
  input5$sd_control <- NULL
  expect_error(do.call(normalBACT, input5), "sd_control")
  input5$sd_control <- 1
  input5$mu_control <- NA
  expect_error(do.call(normalBACT, input5), "mu_control")
})

context("")
test_that("The normalBACT imputes outcomes with the outcome SD", {
  set.seed(700)
  sigma_t <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      sigma_t <<- c(sigma_t, list(...)$sigma_t)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  do.call(normalBACT, input4)
  # Interim fit first, final fit last and the imputed datasets in between
  sigma_impute <- sigma_t[-c(1, length(sigma_t))]
  expect_gt(mean(sigma_impute) / sigma_t[1], 0.85)
})

input6 <- list(mu_treatment = 10, sd_treatment = 1, h0 = 8, N_total = 100,
               lambda = 5, interim_look = 60, EndofStudy = 5,
               prop_loss_to_followup = 0.3, N_impute = 3, number_mcmc = 1000)

context("")
test_that("The normalBACT predictions leave out subjects lost to follow-up", {
  set.seed(800)
  N_t <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      N_t <<- c(N_t, list(...)$N_t)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  out <- do.call(normalBACT, input6)
  expect_equal(out$stop_expected_success, 1)
  # Interim fit, expected success and futility fits by imputation, final fit
  expect_equal(N_t[c(2, 4, 6)], rep(out$N_complete, 3))
  expect_equal(N_t[c(3, 5, 7)], rep(70, 3))
})


input7 <- list(mu_treatment = 10.5, sd_treatment = 1, mu_control = 10,
               sd_control = 1, N_total = 100, lambda = 1,
               interim_look = c(20, 30), EndofStudy = 365, N_impute = 2,
               number_mcmc = 1000)

context("")
test_that("The normalBACT skips looks without two complete subjects in each arm", {
  set.seed(900)
  skipped <- capture_warnings(out <- do.call(normalBACT, input7))
  expect_equal(length(skipped), 2)
  expect_match(skipped[1], "20 subjects is skipped")
  expect_match(skipped[2], "30 subjects is skipped")
  expect_equal(out$N_enrolled, 100)
  expect_equal(out$stop_futility + out$stop_expected_success, 0)
  expect_true(is.na(out$est_interim))
  # Single arm
  input7$mu_control <- input7$sd_control <- NULL
  skipped <- capture_warnings(out <- do.call(normalBACT, input7))
  expect_equal(length(skipped), 2)
  expect_equal(out$N_enrolled, 100)
})

context("")
test_that("The single arm normalBACT does not use historical control data", {
  set.seed(1000)
  out <- do.call(normalBACT, input6)
  input6$mu0_control <- 9
  input6$sd0_control <- 1
  input6$N0_control  <- 40
  set.seed(1000)
  expect_warning(out_historical <- do.call(normalBACT, input6),
                 "not used in a one-arm design")
  expect_equal(out_historical, out)
})


input8 <- list(mu_treatment = 10.5, sd_treatment = 1, mu_control = 10,
               sd_control = 1, N_total = 60, lambda = 3, interim_look = 40,
               EndofStudy = 5, mu0_treatment = 10.5, sd0_treatment = 1,
               N0_treatment = 30, mu0_control = 10, sd0_control = 1,
               N0_control = 40, N_impute = 2, number_mcmc = 1000)

context("")
test_that("The normalBACT historical data are used in each posterior", {
  set.seed(1100)
  N0_t <- N0_c <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      N0_t <<- c(N0_t, list(...)$N0_t)
      N0_c <<- c(N0_c, list(...)$N0_c)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  # Interim fit, expected success and futility fits by imputation, final fit
  expect_warning(do.call(normalBACT, input8), NA)
  expect_equal(N0_t, rep(30, 6))
  expect_equal(N0_c, rep(40, 6))
})
