input1 <- list(hazard_treatment = 0.01, hazard_control = 0.02,
               N_total = 300,
               lambda = c(0.3, 1), lambda_time = c(25),
               interim_look = c(220, 270), EndofStudy = 50)


input2 <- list(hazard_treatment = c(0.01, 0.02), cutpoint = 25,
               EndofStudy = 50,N_impute = 10, N_total = 300,
               lambda = c(0.3, 1), lambda_time = c(25),
               interim_look = c(220, 270), alternative = "less")


input3 <- list(hazard_treatment = 0.05, N_total = 500, EndofStudy = 30,
               prop_loss_to_followup = 1, number_mcmc = 1000)


input4 <- list(hazard_treatment = 0.1, N_total = 100, lambda = 2,
               interim_look = 60, EndofStudy = 30, alternative = "less",
               prop_loss_to_followup = 0, N_impute = 5, number_mcmc = 1000)


input5 <- list(hazard_treatment = 0.1, N_total = 100, EndofStudy = 30,
               alternative = "two-sided", number_mcmc = 1000)


# Fully borrowed historical data without events pulls the hazard below 0.05
input6 <- list(hazard_treatment = 0.1, N_total = 100, lambda = 2,
               interim_look = 60, EndofStudy = 30,
               time0 = rep(30, 500), treatment0 = rep(1, 500),
               event0 = rep(0, 500), fix_alpha = TRUE, N_impute = 3,
               number_mcmc = 1000)


# Single-arm data with S(10) about 0.33 and censoring before surv_time
input7 <- list(time = qexp(ppoints(100), 0.15),
               event = rep(c(1, 1, 1, 0), 25), treatment = rep(1, 100),
               surv_time = 10, N_impute = 3, number_mcmc = 1000)


# Fully borrowed historical data with hazard 0.05 pulls the hazard below 0.08
input8 <- list(time = qexp(ppoints(100), 0.15),
               event = rep(c(1, 1, 1, 0), 25), treatment = rep(1, 100),
               surv_time = 10, time0 = qexp(ppoints(300), 0.05),
               treatment0 = rep(1, 300), event0 = rep(1, 300),
               fix_alpha = TRUE, N_impute = 3, number_mcmc = 1000)


context("")
test_that("The binomial bayesCT is ", {
  set.seed(200)
  expect_equal(do.call(survivalBACT, input1)$hazard_treatment, 0.01)
  expect_equal(do.call(survivalBACT, input2)$margin, 0.5)
  expect_equal(do.call(survivalBACT, input2)$prob_of_accepting_alternative, 0.95)
  input1$alternative <- "lessthan"
  expect_error(do.call(binomialBACT, input1))
})


context("")
test_that("Subjects lost to follow-up can have an event before dropout", {
  set.seed(300)
  output <- do.call(survivalBACT, input3)
  expect_lt(abs(output$est_final - exp(-0.05 * 30)), 0.1)
})


context("")
test_that("The interim analysis keeps events observed before the look", {
  set.seed(400)
  output <- do.call(survivalBACT, input4)
  expect_equal(output$stop_expected_success, 1)
  expect_equal(output$stop_futility, 0)
  expect_equal(output$N_enrolled, 60)
})


context("")
test_that("The single-arm two-sided final analysis tests both tails", {
  set.seed(500)
  expect_gt(do.call(survivalBACT, input5)$post_prob_accept_alternative, 0.95)
})


context("")
test_that("Each imputation uses its own draw of the augmented posterior", {
  set.seed(600)
  pw_exp_impute_orig <- pw_exp_impute
  hazard_impute      <- NULL
  local_mocked_bindings(
    pw_exp_impute = function(time, hazard, maxtime = NULL, cutpoint = NULL) {
      hazard_impute <<- rbind(hazard_impute, hazard)
      pw_exp_impute_orig(time     = time,
                         hazard   = hazard,
                         maxtime  = maxtime,
                         cutpoint = cutpoint)
    },
    .package = "bayesCT")
  do.call(survivalBACT, input6)
  expect_equal(nrow(unique(hazard_impute)), 3)
  expect_true(all(hazard_impute < 0.05))
})


context("")
test_that("The single-arm survival_analysis default h0 is 0.5", {
  set.seed(700)
  output <- do.call(survival_analysis, input7)
  expect_equal(output$margin, 0.5)
  expect_lt(output$post_prob_accept_alternative, 0.05)
  input7$alternative <- "less"
  expect_gt(do.call(survival_analysis, input7)$post_prob_accept_alternative, 0.95)
})


context("")
test_that("The survival_analysis imputes from the augmented posterior", {
  set.seed(800)
  pw_exp_impute_orig <- pw_exp_impute
  hazard_impute      <- NULL
  local_mocked_bindings(
    pw_exp_impute = function(time, hazard, maxtime = NULL, cutpoint = NULL) {
      hazard_impute <<- rbind(hazard_impute, hazard)
      pw_exp_impute_orig(time     = time,
                         hazard   = hazard,
                         maxtime  = maxtime,
                         cutpoint = cutpoint)
    },
    .package = "bayesCT")
  do.call(survival_analysis, input8)
  expect_equal(nrow(unique(hazard_impute)), 3)
  expect_lt(mean(hazard_impute), 0.08)
})






