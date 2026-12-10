input1 <- list(p_treatment = 0.3, p_control = 0.3, h0 = -0.25,
               alternative = "greater", N_total = 200, EndofStudy = 30,
               N_impute = 10, number_mcmc = 1000)

input2 <- list(mu_treatment = 10, mu_control = 10, sd_treatment = 2,
               sd_control = 2, h0 = -2, N_total = 100, EndofStudy = 30,
               N_impute = 10, number_mcmc = 1000)

input3 <- list(hazard_treatment = 0.05, hazard_control = 0.05,
               h0 = -log(2), alternative = "less", N_total = 200,
               EndofStudy = 30, prop_loss_to_followup = 0,
               N_impute = 10, number_mcmc = 1000)

input4 <- list(hazard_treatment = c(0.01, 0.02), cutpoint = 15, h0 = 0,
               N_total = 100, EndofStudy = 30, prop_loss_to_followup = 0,
               N_impute = 10, number_mcmc = 1000)

input5 <- list(p_treatment = 0.6, h0 = 0.3, N_total = 100, EndofStudy = 30,
               N_impute = 10, number_mcmc = 1000)

input6 <- list(mu_treatment = 12, sd_treatment = 2, h0 = 10, N_total = 50,
               EndofStudy = 30, N_impute = 10, number_mcmc = 1000)


context("")
test_that("The two-arm null scenario is at the margin", {
  scenario <- null_scenario(input1)
  expect_equal(scenario$p_treatment, 0.05)
  expect_equal(scenario[names(scenario) != "p_treatment"],
               input1[names(input1) != "p_treatment"])
  input1$alternative <- "less"
  expect_equal(null_scenario(input1)$p_treatment, 0.55)
  input1$alternative <- "two-sided"
  expect_equal(null_scenario(input1)$p_treatment, 0.05)
  input1$h0 <- NULL
  expect_equal(null_scenario(input1)$p_treatment, 0.3)
  expect_equal(null_scenario(input2)$mu_treatment, 8)
  expect_equal(null_scenario(input3)$hazard_treatment, 0.1)
  input3$alternative <- "greater"
  expect_equal(null_scenario(input3)$hazard_treatment, 0.025)
})


context("")
test_that("The single-arm null scenario is at h0", {
  expect_equal(null_scenario(input5)$p_treatment, 0.3)
  expect_equal(null_scenario(input5)$h0, 0.3)
  expect_equal(null_scenario(input6)$mu_treatment, 10)
  hazard <- null_scenario(input4)$hazard_treatment
  expect_equal(exp(-(hazard[1] * 15 + hazard[2] * 15)), 0.5)
  expect_equal(hazard[2] / hazard[1], 2)
  expect_equal(null_scenario(input4)$h0, 0)
  input4$h0 <- NULL
  expect_equal(null_scenario(input4)$hazard_treatment, hazard)
  input4$h0 <- 0.7
  hazard <- null_scenario(input4)$hazard_treatment
  expect_equal(exp(-(hazard[1] * 15 + hazard[2] * 15)), 0.7)
  set.seed(100)
  sim <- pw_exp_sim(hazard = hazard, n = 20000, cutpoint = 15)
  expect_equal(mean(sim$time > 30), 0.7, tolerance = 0.02)
})


context("")
test_that("The null scenario stops when the boundary is out of range", {
  set.seed(200)
  input1$p_control <- 0.2
  expect_error(simulate(input1, no_of_sim = 1))
  input5$h0 <- NULL
  expect_error(simulate(input5, no_of_sim = 1), "h0")
  input4$h0 <- 1
  expect_error(simulate(input4, no_of_sim = 1))
})


context("")
test_that("The two-arm type I error is simulated at the margin", {
  set.seed(200)
  expect_lt(simulate(input1, no_of_sim = 10)$type1_error, 0.5)
  expect_lt(simulate(input2, no_of_sim = 10)$type1_error, 0.5)
  expect_lt(simulate(input3, no_of_sim = 10)$type1_error, 0.5)
})


context("")
test_that("The single-arm survival type I error is simulated at h0", {
  set.seed(200)
  output <- simulate(input4, no_of_sim = 10)
  expect_gt(output$power$power, 0.5)
  expect_lt(output$type1_error, 0.5)
  expect_equal(output$input, input4)
  expect_equal(nrow(output$power), 1)
})


context("")
test_that("The single-arm power and type I error use the same h0", {
  set.seed(200)
  output <- simulate(input5, no_of_sim = 10)
  expect_gt(output$power$power, 0.5)
  expect_lt(output$type1_error, 0.5)
  output <- simulate(input6, no_of_sim = 10)
  expect_gt(output$power$power, 0.5)
  expect_lt(output$type1_error, 0.5)
})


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
