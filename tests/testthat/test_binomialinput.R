context("")
test_that("The binomial_outcome are", {
  expect_equal(binomial_outcome(p_control = 0.91, p_treatment = 0.83)$p_control, 0.91)
  expect_equal(binomial_outcome(p_control = 0.35, p_treatment = 0.32)$p_treatment, 0.32)
})

context("")
test_that("The beta non-informative priors are", {
  expect_equal(beta_prior(a0 = 0.5, b0 = 0.5)$prior, c(0.5, 0.5))
  expect_equal(beta_prior(a0 = 2, b0 = 2)$prior, c(2, 2))
})


context("")
test_that("The data binomial are", {
  expect_equal(data_binomial(treatment = binomialdata$treatment,
                             outcome   = binomialdata$outcome,
                             complete  = binomialdata$complete)$outcome,
               binomialdata$outcome)
})

context("")
test_that("The data binomial loss to follow-up is used in the analysis", {
  input <- data_binomial(treatment  = binomialdata$treatment,
                         outcome    = binomialdata$outcome,
                         complete   = binomialdata$complete,
                         loss_to_fu = 1 - binomialdata$complete)
  expect_equal(input$loss_to_fu, 1 - binomialdata$complete)
  input$loss_to_fu[binomialdata$complete == 1] <- 1
  expect_error(analysis(input, type = "binomial"), "cannot have a complete outcome")
  # The piped input is kept if loss_to_fu is not given
  input <- hypothesis(delta = 0.1) %>%
    data_binomial(treatment = binomialdata$treatment,
                  outcome   = binomialdata$outcome,
                  complete  = binomialdata$complete)
  expect_equal(input$h0, 0.1)
  expect_null(input$loss_to_fu)
})
