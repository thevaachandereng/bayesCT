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
