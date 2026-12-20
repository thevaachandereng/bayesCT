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


# Five treatment and four control subjects without a complete outcome, of whom
# three and one are lost to follow-up
input_loss <- list(treatment       = c(rep(1, 25), rep(0, 15)),
                   outcome         = c(10 + 2 * scale(1:20), rep(NA, 5), 9 + 2 * scale(1:11), rep(NA, 4)),
                   complete        = c(rep(1, 20), rep(0, 5), rep(1, 11), rep(0, 4)),
                   loss_to_fu      = c(rep(0, 22), rep(1, 3), rep(0, 14), 1),
                   N_max_treatment = 50,
                   N_max_control   = 60,
                   N_impute        = 2,
                   number_mcmc     = 1000)

context("")
test_that("The normal_analysis predictions leave out subjects lost to follow-up", {
  set.seed(1100)
  N_t <- N_c <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      N_t <<- c(N_t, list(...)$N_t)
      N_c <<- c(N_c, list(...)$N_c)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  out <- do.call(normal_analysis, input_loss)
  # Interim fit, then expected success and futility fits by imputation
  expect_equal(N_t, c(20, 22, 47, 22, 47))
  expect_equal(N_c, c(11, 14, 59, 14, 59))
  expect_equal(out$N_complete, 31)
  expect_equal(out$N_enrolled, 40)
  # Subjects without a complete outcome are in follow-up by default
  N_t <- N_c <- NULL
  input_loss$loss_to_fu <- NULL
  do.call(normal_analysis, input_loss)
  expect_equal(N_t, c(20, 25, 50, 25, 50))
  expect_equal(N_c, c(11, 15, 60, 15, 60))
})

context("")
test_that("The normal_analysis takes the other subjects as complete", {
  input_loss$complete <- NULL
  input_loss$outcome  <- c(10 + 2 * scale(1:25), 9 + 2 * scale(1:15))
  expect_equal(do.call(normal_analysis, input_loss)$N_complete, 36)
})

context("")
test_that("The normal_analysis checks loss_to_fu", {
  input_loss$loss_to_fu <- c(1, 0)
  expect_error(do.call(normal_analysis, input_loss), "same length")
  input_loss$loss_to_fu <- rep(2, 40)
  expect_error(do.call(normal_analysis, input_loss), "0 and 1")
  input_loss$loss_to_fu <- c(1, rep(0, 39))
  expect_error(do.call(normal_analysis, input_loss), "cannot have a complete outcome")
})

context("")
test_that("The data normal loss to follow-up is used in the analysis", {
  input <- data_normal(treatment  = input_loss$treatment,
                       outcome    = input_loss$outcome,
                       complete   = input_loss$complete,
                       loss_to_fu = 1 - input_loss$complete)
  expect_equal(input$loss_to_fu, 1 - input_loss$complete)
  input$loss_to_fu[1] <- 1
  expect_error(analysis(input, type = "normal"), "cannot have a complete outcome")
  # The piped input is kept if loss_to_fu is not given
  input <- hypothesis(delta = 0.1) %>%
    data_normal(treatment = input_loss$treatment,
                outcome   = input_loss$outcome,
                complete  = input_loss$complete)
  expect_equal(input$h0, 0.1)
  expect_null(input$loss_to_fu)
})

context("")
test_that("The normal_analysis takes loss_to_fu as a logical, matrix or factor", {
  set.seed(1200)
  N_t <- N_c <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      N_t <<- c(N_t, list(...)$N_t)
      N_c <<- c(N_c, list(...)$N_c)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  input_loss$N_max_treatment <- input_loss$N_max_control <- NULL
  for (type in c(as.logical, as.matrix, factor)) {
    N_t <- N_c <- NULL
    input <- input_loss
    input$loss_to_fu <- type(input_loss$loss_to_fu)
    suppressMessages(do.call(normal_analysis, input))
    expect_equal(N_t, c(20, 22, 22, 22, 22))
    expect_equal(N_c, c(11, 14, 14, 14, 14))
  }
})

context("")
test_that("The normal_analysis stops if an arm has fewer than two subjects with complete data", {
  input_loss$loss_to_fu <- NULL
  # One control subject with a complete outcome
  input_loss$complete <- c(rep(1, 20), rep(0, 5), 1, rep(0, 14))
  expect_error(do.call(normal_analysis, input_loss), "fewer than two subjects with complete data")
  # Historical control data do not replace the outcomes of the control arm
  input_loss$complete    <- c(rep(1, 20), rep(0, 20))
  input_loss$mu0_control <- 9
  input_loss$sd0_control <- 2
  input_loss$N0_control  <- 40
  expect_error(do.call(normal_analysis, input_loss), "fewer than two subjects with complete data")
  # Treatment arm
  input_loss$complete <- c(1, rep(0, 24), rep(1, 11), rep(0, 4))
  expect_error(do.call(normal_analysis, input_loss), "fewer than two subjects with complete data")
  # Single arm
  input_single$N_max_treatment <- 150
  input_single$complete        <- c(1, rep(0, 99))
  expect_error(do.call(normal_analysis, input_single), "fewer than two subjects with complete data")
  # No control subject is enrolled in a two-arm trial
  input_single$complete      <- NULL
  input_single$N_max_control <- 60
  expect_error(do.call(normal_analysis, input_single), "fewer than two subjects with complete data")
  # Also if the total sample size is reached
  input_single$N_max_treatment <- 40
  expect_error(suppressMessages(do.call(normal_analysis, input_single)),
               "fewer than two subjects with complete data")
})

context("")
test_that("The normal_analysis checks treatment and complete", {
  input <- input_loss
  input$complete <- c(1, 0, 1)
  expect_error(do.call(normal_analysis, input), "'complete' must be")
  input$complete <- c(2, input_loss$complete[-1])
  expect_error(do.call(normal_analysis, input), "'complete' must be")
  input <- input_loss
  input$treatment <- c(1, 0)
  expect_error(do.call(normal_analysis, input), "'treatment' must be")
  input$treatment <- c(2, input_loss$treatment[-1])
  expect_error(do.call(normal_analysis, input), "'treatment' must be")
})

context("")
test_that("The normal_analysis takes treatment and complete as a logical, matrix or factor", {
  set.seed(1250)
  out <- do.call(normal_analysis, input_loss)
  for (type in c(as.logical, as.matrix, factor)) {
    input <- input_loss
    input$treatment <- type(input_loss$treatment)
    input$complete  <- type(input_loss$complete)
    set.seed(1250)
    expect_equal(do.call(normal_analysis, input), out)
  }
})

context("")
test_that("The single-arm normal_analysis does not use historical control data", {
  N0_c <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      N0_c <<- c(N0_c, list(...)$N0_c)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  input_single$N_max_treatment <- 150
  set.seed(1300)
  out <- do.call(normal_analysis, input_single)
  input_single$mu0_control <- 9
  input_single$sd0_control <- 2
  input_single$N0_control  <- 40
  set.seed(1300)
  expect_warning(out_historical <- do.call(normal_analysis, input_single),
                 "not used in a one-arm design")
  expect_equal(out_historical, out)
  expect_null(N0_c)
})

context("")
test_that("The normal_analysis historical data are used in each posterior", {
  set.seed(1400)
  N0_t <- N0_c <- NULL
  local_mocked_bindings(
    bdpnormal = function(...) {
      N0_t <<- c(N0_t, list(...)$N0_t)
      N0_c <<- c(N0_c, list(...)$N0_c)
      bayesDP::bdpnormal(...)
    },
    .package = "bayesCT")
  input_interim$mu0_treatment <- 10
  input_interim$sd0_treatment <- 2
  input_interim$N0_treatment  <- 30
  input_interim$mu0_control   <- 9
  input_interim$sd0_control   <- 2
  input_interim$N0_control    <- 40
  # Interim fit, then expected success and futility fits by imputation
  expect_warning(do.call(normal_analysis, input_interim), NA)
  expect_equal(N0_t, rep(30, 5))
  expect_equal(N0_c, rep(40, 5))
})
