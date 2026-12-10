context("")
test_that("The piecewise exponential simulate are", {
  suppressWarnings(RNGversion("3.5.0"))
  set.seed(200)
  expect_equal(pw_exp_sim(hazard = 0.01, n = 100)$event, rep(1, 100))
  expect_equal(pw_exp_sim(hazard = c(0.01, 0.005), n = 100, cutpoint = 20)$event, rep(1, 100))
  expect_equal(max(pw_exp_sim(hazard = c(0.00, 0.005, 0.02), n = 100, cutpoint = c(50, 60), maxtime = 80)$time), 80)
  expect_error(pw_exp_sim(hazard = c(0.00, 0.005), n = 100, cutpoint = c(50, 70), maxtime = 80))
  expect_error(pw_exp_sim(hazard = 0.02, n = 100, cutpoint = 50, maxtime = 51))
  expect_error(pw_exp_sim(hazard = c(0.01, 0.005), n = 100, cutpoint = c(20, 40)))
  expect_error(pw_exp_sim(hazard = c(0.02, 0.01), n = -100, cutpoint = 50, maxtime = 51))
  expect_error(pw_exp_sim(hazard = c(-0.01, 0.005, 0.01), n = 100, cutpoint = c(50, 70)))
})

context("")
test_that("The piecewise exponential impute are", {
  suppressWarnings(RNGversion("3.5.0"))
  set.seed(200)
  expect_equal(pw_exp_impute(time = 20, hazard = 0.00)$event, 1)
  expect_equal(pw_exp_impute(time = 14, hazard = c(0.01, 0.05), cutpoint = 20)$event, 1)
  expect_equal(pw_exp_impute(time = 21, hazard = c(0.01, 0.05), cutpoint = 20)$event, 1)
  expect_equal(pw_exp_impute(time = 56, hazard = c(0.02, 0.01), cutpoint = 50, maxtime = 20)$time, 20)
  expect_equal(pw_exp_impute(time = 56, hazard = c(0.02, 0.01, 0.1), cutpoint = c(10, 15), maxtime = 20)$time, 20)
  expect_equal(pw_exp_impute(time = 0.1, hazard = c(0.02, 0.01, 0.1), cutpoint = c(10, 15))$event, 1)
  expect_error(pw_exp_impute(time = 0.1, hazard = 0.02, cutpoint = 10))
  expect_error(pw_exp_impute(time = -0.1, hazard = c(0.02, 0.01, 0.1), cutpoint = c(10, 15)))
  expect_error(pw_exp_impute(time = 22, hazard = c(0.00, 0.005), cutpoint = c(50, 70), maxtime = 51))
  expect_error(pw_exp_impute(time = c(28, 99), hazard = c(-0.01, 0.005, 0.01), cutpoint = c(50, 70)))
})

probs <- c(0.1, 0.25, 0.5, 0.75, 0.9)

context("")
test_that("The piecewise exponential impute matches the simulation conditioned on the observed time", {
  set.seed(200)
  expect_equal(mean(pw_exp_impute(time = rep(30, 10000), hazard = 0.05)$time - 30), 20, tolerance = 0.05)
  expect_equal(mean(pw_exp_impute(time = rep(30, 10000), hazard = c(0.01, 0.05), cutpoint = 20)$time - 30), 20, tolerance = 0.05)
  sim    <- pw_exp_sim(hazard = c(0.01, 0.05), n = 50000, cutpoint = 20)$time
  impute <- pw_exp_impute(time = rep(10, 10000), hazard = c(0.01, 0.05), cutpoint = 20)$time
  expect_equal(quantile(impute, probs), quantile(sim[sim > 10], probs), tolerance = 0.05)
  sim    <- pw_exp_sim(hazard = c(0.02, 0.005, 0.05, 0.01), n = 50000, cutpoint = c(10, 25, 40))$time
  impute <- pw_exp_impute(time = rep(15, 10000), hazard = c(0.02, 0.005, 0.05, 0.01), cutpoint = c(10, 25, 40))$time
  expect_equal(quantile(impute, probs), quantile(sim[sim > 15], probs), tolerance = 0.05)
  impute <- pw_exp_impute(time = rep(30, 10000), hazard = c(0.02, 0.005, 0.05, 0.01), cutpoint = c(10, 25, 40))$time
  expect_equal(quantile(impute, probs), quantile(sim[sim > 30], probs), tolerance = 0.05)
})

context("")
test_that("The piecewise exponential impute respects the observed time and maxtime", {
  set.seed(200)
  time   <- runif(1000, 0, 100)
  impute <- pw_exp_impute(time = time, hazard = c(0.02, 0, 0.05), cutpoint = c(10, 30))
  expect_true(all(impute$time >= time))
  expect_true(all(impute$time[time >= 10 & time < 30] >= 30))
  impute <- pw_exp_impute(time = time, hazard = c(0.02, 0, 0.05), cutpoint = c(10, 30), maxtime = 60)
  expect_true(all(impute$time <= 60))
  expect_equal(impute$time[time >= 60], rep(60, sum(time >= 60)))
  expect_equal(impute$event, as.numeric(impute$time < 60))
  sim    <- pw_exp_sim(hazard = c(0.02, 0, 0.05), n = 50000, cutpoint = c(10, 30))$time
  impute <- pw_exp_impute(time = rep(20, 10000), hazard = c(0.02, 0, 0.05), cutpoint = c(10, 30), maxtime = 50)
  expect_equal(mean(impute$event), mean(sim[sim > 20] <= 50), tolerance = 0.05)
})

context("")
test_that("The piecewise exponential returns an empty dataset for no subjects", {
  empty <- data.frame(time = numeric(0), event = numeric(0))
  expect_equal(pw_exp_impute(time = numeric(0), hazard = 0.01), empty)
  expect_equal(pw_exp_impute(time = numeric(0), hazard = c(0.01, 0.05), cutpoint = 20, maxtime = 50), empty)
  expect_equal(pw_exp_sim(hazard = 0.01, n = 0), empty)
  expect_equal(pw_exp_sim(hazard = c(0.01, 0.05), n = 0, cutpoint = 20, maxtime = 50), empty)
  expect_error(pw_exp_sim(hazard = 0.01, n = 2.5))
})

