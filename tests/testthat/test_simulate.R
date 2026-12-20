input1 <- list(p_treatment = 0.3, p_control = 0.3, h0 = -0.25,
               alternative = "greater", N_total = 200, EndofStudy = 30,
               N_impute = 10, number_mcmc = 1000)

input2 <- list(mu_treatment = 10, mu_control = 10, sd_treatment = 2,
               sd_control = 2, h0 = -2, N_total = 100, EndofStudy = 30,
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
})


context("")
test_that("The single-arm null scenario is at h0", {
  expect_equal(null_scenario(input5)$p_treatment, 0.3)
  expect_equal(null_scenario(input5)$h0, 0.3)
  expect_equal(null_scenario(input6)$mu_treatment, 10)
})


context("")
test_that("The null scenario stops when the boundary is out of range", {
  set.seed(200)
  input1$p_control <- 0.2
  expect_error(simulate(input1, no_of_sim = 1))
  input5$h0 <- NULL
  expect_error(simulate(input5, no_of_sim = 1), "h0")
})


context("")
test_that("The two-arm type I error is simulated at the margin", {
  set.seed(200)
  expect_lt(simulate(input1, no_of_sim = 10)$type1_error, 0.5)
  expect_lt(simulate(input2, no_of_sim = 10)$type1_error, 0.5)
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


context("")
test_that("Only binomial and normal outcomes are supported", {
  expect_error(simulate(list(hazard_treatment = 0.1, N_total = 100,
                             EndofStudy = 30), no_of_sim = 1), "p_treatment")
  expect_error(analysis(list(), type = "survival"), "binomial")
})


context("")
test_that("The null boundary errors name delta", {
  expect_error(null_scenario(list(p_treatment = 0.3, h0 = 0)), "delta")
  expect_error(null_scenario(list(p_treatment = 0.9, p_control = 0.95,
                                  h0 = 0.1)), "delta")
})


context("")
test_that("The single-arm simulation gives one warning for historical control data", {
  set.seed(300)
  out <- simulate(input5, no_of_sim = 3)
  input5$y0_control <- 10
  input5$N0_control <- 40
  set.seed(300)
  one_arm <- capture_warnings(out_historical <- simulate(input5, no_of_sim = 3))
  expect_equal(length(one_arm), 1)
  expect_match(one_arm, "not used in a one-arm design")
  expect_equal(out_historical, out)
  # Normal outcome
  set.seed(400)
  out <- simulate(input6, no_of_sim = 3)
  input6$mu0_control <- 9
  input6$sd0_control <- 2
  input6$N0_control  <- 40
  set.seed(400)
  one_arm <- capture_warnings(out_historical <- simulate(input6, no_of_sim = 3))
  expect_equal(length(one_arm), 1)
  expect_equal(out_historical, out)
  # Two arms
  input1$y0_control <- 10
  input1$N0_control <- 40
  expect_warning(out <- simulate(input1, no_of_sim = 2), NA)
  expect_equal(out$input$N0_control, 40)
})
