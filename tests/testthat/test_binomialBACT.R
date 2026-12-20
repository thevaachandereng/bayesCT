input1 <- list(p_control = 0.12, p_treatment = 0.08,
               y0_treatment = 8, N0_treatment = 90, N_impute = 10,
               y0_control = 13, N0_control = 95, N_total = 300,
               lambda = c(0.3, 1), lambda_time = c(25),
               interim_look = c(220, 270), EndofStudy = 50)


input2 <- list(p_treatment = 0.09, EndofStudy = 50,
               y0_treatment = 8, N0_treatment = 90,
               N_impute = 10, N_total = 300,
               lambda = c(0.3, 1), lambda_time = c(25),
               interim_look = c(220, 270), alternative = "less", h0 = 0.12)

input3 <- list(p_control = 0.12, p_treatment = 0.08, N_impute = 10,
               N_total = 500, lambda = c(0.3, 1), lambda_time = c(25),
               interim_look = c(420, 470), EndofStudy = 50, alternative = "two-sided")

input4 <- list(p_treatment = 0.8, h0 = 0.5, N_impute = 5,
               number_mcmc = 1000, N_total = 100, EndofStudy = 10)

input5 <- list(p_treatment = 0.8, h0 = 0.5, N_impute = 5,
               number_mcmc = 1000, N_total = 100,
               interim_look = 60, EndofStudy = 10)

input6 <- list(treatment = rep(1, 50), outcome = rep(c(1, 0), 25), h0 = 0,
               N_impute = 2, number_mcmc = 1000)

input7 <- list(treatment = rep(1, 50), outcome = rep(c(1, 1, 1, 1, 0), 10),
               h0 = 0.5, N_impute = 2, number_mcmc = 1000)

context("")
test_that("The binomial bayesCT is ", {
  set.seed(200)
  expect_equal(do.call(binomialBACT, input1)$p_treatment, 0.08)
  expect_equal(do.call(binomialBACT, input1)$p_control, 0.12)
  expect_equal(do.call(binomialBACT, input2)$p_treatment, 0.09)
  expect_equal(do.call(binomialBACT, input3)$prob_of_accepting_alternative, 0.95)
  input1$p_control <- 1.2
  expect_error(do.call(binomialBACT, input1))
  input1$p_control <- 0.5
  input1$alternative <- "lessthan"
  expect_error(do.call(binomialBACT, input1))
})

context("")
test_that("The single arm binomial bayesCT tests against h0", {
  set.seed(300)
  expect_gt(do.call(binomialBACT, input4)$post_prob_accept_alternative, 0.95)
  expect_equal(do.call(binomialBACT, input5)$stop_expected_success, 1)
  input4$alternative <- "two-sided"
  expect_gt(do.call(binomialBACT, input4)$post_prob_accept_alternative, 0.95)
  input4$p_treatment <- 0.2
  input4$alternative <- "greater"
  expect_lt(do.call(binomialBACT, input4)$post_prob_accept_alternative, 0.05)
  input4$alternative <- "less"
  expect_gt(do.call(binomialBACT, input4)$post_prob_accept_alternative, 0.95)
  input4$h0 <- 0
  expect_error(do.call(binomialBACT, input4))
})

context("")
test_that("The single arm binomial_analysis requires h0 between 0 and 1", {
  expect_error(do.call(binomial_analysis, input6), "h0")
  input6$h0 <- 1
  expect_error(do.call(binomial_analysis, input6), "h0")
})

context("")
test_that("The single arm binomial_analysis tests against h0", {
  set.seed(400)
  expect_gt(do.call(binomial_analysis, input7)$post_prob_accept_alternative, 0.95)
  input7$alternative <- "two-sided"
  expect_gt(do.call(binomial_analysis, input7)$post_prob_accept_alternative, 0.95)
  input7$alternative <- "less"
  expect_lt(do.call(binomial_analysis, input7)$post_prob_accept_alternative, 0.05)
})

context("")
test_that("The single arm h0 errors name delta", {
  input4$h0 <- 0
  expect_error(do.call(binomialBACT, input4), "delta")
  expect_error(do.call(binomial_analysis, input6), "delta")
})

input8 <- list(p_treatment = 0.9, h0 = 0.3, N_total = 100, lambda = 5,
               interim_look = 60, EndofStudy = 5, prop_loss_to_followup = 0.3,
               N_impute = 3, number_mcmc = 1000)

context("")
test_that("The binomialBACT predictions leave out subjects lost to follow-up", {
  set.seed(500)
  N_t <- NULL
  local_mocked_bindings(
    bdpbinomial = function(...) {
      N_t <<- c(N_t, list(...)$N_t)
      bayesDP::bdpbinomial(...)
    },
    .package = "bayesCT")
  out <- do.call(binomialBACT, input8)
  expect_equal(out$stop_expected_success, 1)
  # Interim fit, expected success and futility fits by imputation, final fit
  expect_equal(N_t[c(2, 4, 6)], rep(out$N_complete, 3))
  expect_equal(N_t[c(3, 5, 7)], rep(70, 3))
})


input9 <- list(p_treatment = 0.5, p_control = 0.3, N_total = 100, lambda = 1,
               interim_look = c(20, 30), EndofStudy = 365, N_impute = 2,
               number_mcmc = 1000)

context("")
test_that("The binomialBACT skips looks without complete subjects in each arm", {
  set.seed(600)
  skipped <- capture_warnings(out <- do.call(binomialBACT, input9))
  expect_equal(length(skipped), 2)
  expect_match(skipped[1], "20 subjects is skipped")
  expect_match(skipped[2], "30 subjects is skipped")
  expect_equal(out$N_enrolled, 100)
  expect_equal(out$stop_futility + out$stop_expected_success, 0)
  expect_true(is.na(out$est_interim))
})


input10 <- list(treatment = c(rep(1, 25), rep(0, 15)), outcome = rep(c(1, 0), 20),
                N_max_treatment = 50, N_max_control = 60, N_impute = 2,
                number_mcmc = 1000)

context("")
test_that("The binomial_analysis enrolls each arm up to its maximum", {
  set.seed(700)
  N_t <- N_c <- NULL
  local_mocked_bindings(
    bdpbinomial = function(...) {
      N_t <<- c(N_t, list(...)$N_t)
      N_c <<- c(N_c, list(...)$N_c)
      bayesDP::bdpbinomial(...)
    },
    .package = "bayesCT")
  do.call(binomial_analysis, input10)
  # Interim fit, then expected success and futility fits by imputation
  expect_equal(N_t, c(25, 25, 50, 25, 50))
  expect_equal(N_c, c(15, 15, 60, 15, 60))
  # Only the treatment arm is still enrolling
  N_t <- N_c <- NULL
  input10$N_max_control <- NULL
  do.call(binomial_analysis, input10)
  expect_equal(N_t, c(25, 25, 50, 25, 50))
  expect_equal(N_c, rep(15, 5))
  # An arm cannot be above its maximum
  input10$N_max_treatment <- 20
  input10$N_max_control   <- 60
  expect_error(do.call(binomial_analysis, input10), "exceeds maximum")
})

context("")
test_that("The single arm binomial_analysis runs at an interim analysis", {
  set.seed(800)
  input7$N_max_treatment <- 100
  out <- do.call(binomial_analysis, input7)
  expect_equal(out$N_max_treatment, 100)
  expect_equal(out$N_max_control, 0)
  expect_equal(out$stop_expected_success, 1)
})


# Five treatment and four control subjects without a complete outcome, of whom
# three and one are lost to follow-up
input11 <- list(treatment       = c(rep(1, 25), rep(0, 15)),
                outcome         = c(rep(c(1, 0), 10), rep(NA, 5), rep(c(1, 0, 0), 4)[1:11], rep(NA, 4)),
                complete        = c(rep(1, 20), rep(0, 5), rep(1, 11), rep(0, 4)),
                loss_to_fu      = c(rep(0, 22), rep(1, 3), rep(0, 14), 1),
                N_max_treatment = 50,
                N_max_control   = 60,
                N_impute        = 2,
                number_mcmc     = 1000)

context("")
test_that("The binomial_analysis predictions leave out subjects lost to follow-up", {
  set.seed(900)
  N_t <- N_c <- NULL
  local_mocked_bindings(
    bdpbinomial = function(...) {
      N_t <<- c(N_t, list(...)$N_t)
      N_c <<- c(N_c, list(...)$N_c)
      bayesDP::bdpbinomial(...)
    },
    .package = "bayesCT")
  out <- do.call(binomial_analysis, input11)
  # Interim fit, then expected success and futility fits by imputation
  expect_equal(N_t, c(20, 22, 47, 22, 47))
  expect_equal(N_c, c(11, 14, 59, 14, 59))
  expect_equal(out$N_complete, 31)
  expect_equal(out$N_enrolled, 40)
  # Subjects without a complete outcome are in follow-up by default
  N_t <- N_c <- NULL
  input11$loss_to_fu <- NULL
  do.call(binomial_analysis, input11)
  expect_equal(N_t, c(20, 25, 50, 25, 50))
  expect_equal(N_c, c(11, 15, 60, 15, 60))
})

context("")
test_that("The binomial_analysis takes the other subjects as complete", {
  input11$complete <- NULL
  input11$outcome  <- rep(c(1, 0), 20)
  expect_equal(do.call(binomial_analysis, input11)$N_complete, 36)
})

context("")
test_that("The binomial_analysis checks loss_to_fu", {
  input11$loss_to_fu <- c(1, 0)
  expect_error(do.call(binomial_analysis, input11), "same length")
  input11$loss_to_fu <- rep(2, 40)
  expect_error(do.call(binomial_analysis, input11), "0 and 1")
  input11$loss_to_fu <- c(1, rep(0, 39))
  expect_error(do.call(binomial_analysis, input11), "cannot have a complete outcome")
})

context("")
test_that("The binomial_analysis takes loss_to_fu as a logical, matrix or factor", {
  set.seed(1000)
  N_t <- N_c <- NULL
  local_mocked_bindings(
    bdpbinomial = function(...) {
      N_t <<- c(N_t, list(...)$N_t)
      N_c <<- c(N_c, list(...)$N_c)
      bayesDP::bdpbinomial(...)
    },
    .package = "bayesCT")
  input11$N_max_treatment <- input11$N_max_control <- NULL
  for (type in c(as.logical, as.matrix, factor)) {
    N_t <- N_c <- NULL
    input <- input11
    input$loss_to_fu <- type(input11$loss_to_fu)
    suppressMessages(do.call(binomial_analysis, input))
    expect_equal(N_t, c(20, 22, 22, 22, 22))
    expect_equal(N_c, c(11, 14, 14, 14, 14))
  }
})


input12 <- list(treatment       = rep(c(1, 0), each = 40),
                outcome         = c(rep(c(1, 0, 0, 0), 10), rep(NA, 40)),
                complete        = rep(c(1, 0), each = 40),
                N_max_treatment = 60,
                N_max_control   = 60,
                y0_control      = 10,
                N0_control      = 40,
                N_impute        = 5,
                number_mcmc     = 1000)

context("")
test_that("The binomial_analysis stops if an arm has no subjects with complete data", {
  # Historical control data do not replace the outcomes of the control arm
  expect_error(do.call(binomial_analysis, input12), "no subjects with complete data")
  input12$y0_control <- input12$N0_control <- NULL
  expect_error(do.call(binomial_analysis, input12), "no subjects with complete data")
  # Treatment arm
  input12$treatment <- rep(c(0, 1), each = 40)
  expect_error(do.call(binomial_analysis, input12), "no subjects with complete data")
  # Single arm
  input12$treatment       <- rep(1, 80)
  input12$complete        <- rep(0, 80)
  input12$N_max_treatment <- 100
  input12$N_max_control   <- NULL
  input12$h0              <- 0.3
  expect_error(do.call(binomial_analysis, input12), "no subjects with complete data")
  # No control subject is enrolled in a two-arm trial
  input10$treatment     <- rep(1, 40)
  input10$N_max_control <- 60
  expect_error(do.call(binomial_analysis, input10), "no subjects with complete data")
  # Also if the total sample size is reached
  input10$N_max_treatment <- 30
  input10$N_max_control   <- 10
  input10$h0              <- 0.3
  expect_error(suppressMessages(do.call(binomial_analysis, input10)), "no subjects with complete data")
})

context("")
test_that("The binomial_analysis checks treatment and complete", {
  input <- input11
  input$complete <- c(1, 0, 1)
  expect_error(do.call(binomial_analysis, input), "'complete' must be")
  input$complete <- c(2, input11$complete[-1])
  expect_error(do.call(binomial_analysis, input), "'complete' must be")
  input <- input11
  input$treatment <- c(1, 0)
  expect_error(do.call(binomial_analysis, input), "'treatment' must be")
  input$treatment <- c(2, input11$treatment[-1])
  expect_error(do.call(binomial_analysis, input), "'treatment' must be")
})

context("")
test_that("The binomial_analysis takes treatment and complete as a logical, matrix or factor", {
  set.seed(1050)
  out <- do.call(binomial_analysis, input11)
  for (type in c(as.logical, as.matrix, factor)) {
    input <- input11
    input$treatment <- type(input11$treatment)
    input$complete  <- type(input11$complete)
    set.seed(1050)
    expect_equal(do.call(binomial_analysis, input), out)
  }
})

context("")
test_that("The single arm binomial bayesCT does not use historical control data", {
  set.seed(1100)
  out <- do.call(binomialBACT, input5)
  input5$y0_control <- 10
  input5$N0_control <- 40
  set.seed(1100)
  expect_warning(out_historical <- do.call(binomialBACT, input5),
                 "not used in a one-arm design")
  expect_equal(out_historical, out)
  # The data are not checked either, as they are not used
  input5$y0_control <- 0
  expect_warning(do.call(binomialBACT, input5), "not used in a one-arm design")
})

context("")
test_that("The single arm binomial_analysis does not use historical control data", {
  input7$N_max_treatment <- 100
  set.seed(1200)
  out <- do.call(binomial_analysis, input7)
  input7$y0_control <- 10
  input7$N0_control <- 40
  set.seed(1200)
  expect_warning(out_historical <- do.call(binomial_analysis, input7),
                 "not used in a one-arm design")
  expect_equal(out_historical, out)
})


input13 <- list(p_treatment = 0.5, p_control = 0.3, N_total = 60, lambda = 3,
                interim_look = 40, EndofStudy = 5, y0_treatment = 15,
                N0_treatment = 30, y0_control = 12, N0_control = 40,
                N_impute = 2, number_mcmc = 1000)

context("")
test_that("The binomial historical data are used in each posterior", {
  set.seed(1300)
  N0_t <- N0_c <- NULL
  local_mocked_bindings(
    bdpbinomial = function(...) {
      N0_t <<- c(N0_t, list(...)$N0_t)
      N0_c <<- c(N0_c, list(...)$N0_c)
      bayesDP::bdpbinomial(...)
    },
    .package = "bayesCT")
  # Interim fit, expected success and futility fits by imputation, final fit
  expect_warning(do.call(binomialBACT, input13), NA)
  expect_equal(N0_t, rep(30, 6))
  expect_equal(N0_c, rep(40, 6))
  # Single arm, with historical data for the treatment arm only
  N0_t <- N0_c <- NULL
  input13$p_control <- input13$y0_control <- input13$N0_control <- NULL
  input13$h0 <- 0.3
  expect_warning(do.call(binomialBACT, input13), NA)
  expect_equal(N0_t, rep(30, 6))
  expect_null(N0_c)
  # Analysis of a two-arm trial
  N0_t <- N0_c <- NULL
  input10$y0_treatment <- 15
  input10$N0_treatment <- 30
  input10$y0_control   <- 12
  input10$N0_control   <- 40
  expect_warning(do.call(binomial_analysis, input10), NA)
  expect_equal(N0_t, rep(30, 5))
  expect_equal(N0_c, rep(40, 5))
})
