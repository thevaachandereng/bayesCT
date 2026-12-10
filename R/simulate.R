#' @title Simulation wrapper for binomial and normal
#'
#' @description Wrapper function for complete binomial and normal function to
#'   compute power and type I error.
#'
#' @param input list. Input function for all inputs in binomial, normal, and
#'   survival.
#' @param no_of_sim numeric. Number of simulations to run.
#' @param .data NULL. Stores the proportion of control and treatment, please do
#'   not fill it in.
#'
#' @details The type I error is simulated with the same design, h0 and
#'   alternative as the power, with the true treatment parameter moved to the
#'   boundary of the null hypothesis. For a single-arm trial, p_treatment
#'   (binomial) or mu_treatment (normal) is set to h0, and hazard_treatment
#'   (survival) is scaled so that the survival at EndofStudy equals h0 (0.5
#'   when h0 = 0). For a two-arm trial, the treatment effect is set to h0, or
#'   -h0 for \code{alternative = "less"}: p_treatment = p_control + h0,
#'   mu_treatment = mu_control + h0 and hazard_treatment = hazard_control *
#'   exp(h0), as the survival effect is the log hazard ratio.
#'
#' @return A list with results of the simulation (power and type I error) and
#'   the input.
#'
#' \describe{
#'   \item{\code{input}}{
#'     A list of input values used in the trial simulation.}
#'   \item{\code{power}}{
#'     data frame. A data frame with the interim look and power at each look.}
#'   \item{\code{type1_error}}{
#'     scalar. The type I error or the proportion of times the trial rejects the null
#'     when the parameters are simulated at the boundary of the null hypothesis.}
#'   \item{\code{est_final}}{
#'     vector. The final estimate of the difference in posterior estimate of
#'     treatment and posterior estimate of the control group for all the
#'     simulations.}
#'   \item{\code{post_prob_accept_alternative}}{
#'     vector. The final probability of accepting the alternative for the
#'     simulations.}
#'   \item{\code{N_enrolled}}{
#'     vector. The number of patients enrolled in the trial (sum of control
#'     and experimental group for each simulation).}
#'   \item{\code{stop_futility}}{
#'     vector. Did the trial stop for futility during imputation of patient
#'     who had loss to follow up? 1 for yes and 0 for no.}
#'   \item{\code{stop_expect_success}}{
#'     vector. Did the trial stop for early success during imputation of patient
#'     who had loss to follow up? 1 for yes and 0 for no.}
#'
#' }
#'
#' @importFrom stats rbinom glm
#' @importFrom dplyr mutate filter group_by bind_rows select n
#' @importFrom purrr map_dbl
#' @importFrom bayesDP bdpbinomial
#'
#' @export simulate

simulate <- function(input, no_of_sim = 10000, .data = NULL) {
  output_power <- list()
  output_type1 <- list()

  # Type I error scenario: truth at the boundary of the null hypothesis
  input_t1 <- null_scenario(input)

  if (!is.null(input_t1$p_treatment)) {
    for (i in 1:no_of_sim) {
      output_power[[i]] <- do.call(binomialBACT, input)
      output_type1[[i]] <- do.call(binomialBACT, input_t1)
    }
  } else if (!is.null(input_t1$mu_treatment)) {
    for (i in 1:no_of_sim) {
      output_power[[i]] <- do.call(normalBACT, input)
      output_type1[[i]] <- do.call(normalBACT, input_t1)
    }
  } else if (!is.null(input_t1$hazard_treatment)) {
    for (i in 1:no_of_sim) {
      output_power[[i]] <- do.call(survivalBACT, input)
      output_type1[[i]] <- do.call(survivalBACT, input_t1)
    }
  }

  prob_ha <- output_power %>%
    map_dbl(c("post_prob_accept_alternative"))
  N_stop <- output_power %>%
    map_dbl(c("N_enrolled"))
  expect_success <- output_power %>%
    map_dbl(c("stop_expected_success"))
  stop_fail <- output_power %>%
    map_dbl(c("stop_futility"))
  est_final <- output_power %>%
    map_dbl(c("est_final"))

  looks <- unique(sort(c(output_power[[1]]$interim_look,
                         output_power[[1]]$N_max)))
  power <- rep(0, length(looks))

  if (length(looks) > 1) {
    for(m in 1:(length(looks) - 1)) {
      if (m == 1) {
        power[1] <- mean((N_stop == looks[m] & expect_success == 1 &
                            prob_ha > output_power[[1]]$prob_of_accepting_alternative))
      } else {
        power[m] <- mean((N_stop == looks[m] & expect_success == 1 &
                            prob_ha > output_power[[1]]$prob_of_accepting_alternative)) +
          power[m - 1]
      }
    }
    power[length(looks)] <- mean((N_stop == looks[length(looks)] &
                                    prob_ha > output_power[[1]]$prob_of_accepting_alternative)) +
      power[length(looks) - 1]
  } else {
    power[length(looks)] <- mean((N_stop == looks[length(looks)] &
                                    prob_ha > output_power[[1]]$prob_of_accepting_alternative))
  }

  power <- data.frame(interim_looks = looks,
                      power = power)

  prob_ha_t1 <- output_type1 %>%
    map_dbl(c("post_prob_accept_alternative"))
  stop_futility_t1 <- output_type1 %>%
    map_dbl(c("stop_futility"))

  # Same rule as power: trials stopped for futility do not succeed
  type1_error <- mean(stop_futility_t1 == 0 &
                        prob_ha_t1 > output_power[[1]]$prob_of_accepting_alternative)

  return(list(input                         = input,
              power                         = power,
              type1_error                   = type1_error,
              est_final                     = est_final,
              post_prob_accept_alternative  = prob_ha,
              N_enrolled                    = N_stop,
              stop_expect_success           = expect_success,
              stop_futility                 = stop_fail))

}


#' @title Type I error scenario for the simulation wrapper
#'
#' @description Moves the true treatment parameter to the boundary of the null
#'   hypothesis, keeping h0, alternative and all other inputs of the power
#'   simulation.
#'
#' @inheritParams simulate
#'
#' @return The input list with the treatment parameter at the null boundary.
#'
#' @noRd

null_scenario <- function(input) {
  # Same defaults as binomialBACT, normalBACT and survivalBACT
  h0          <- ifelse(is.null(input$h0), 0, input$h0)
  alternative <- ifelse(is.null(input$alternative), "greater", input$alternative)

  # Two-arm boundary: effect = h0 ('greater', 'two-sided') or -h0 ('less')
  margin <- ifelse(alternative == "less", -h0, h0)

  if (!is.null(input$p_treatment)) {
    if (!is.null(input$p_control)) {
      input$p_treatment <- input$p_control + margin
    } else {
      stopifnot(h0 > 0 & h0 < 1)
      input$p_treatment <- h0
    }
    stopifnot(input$p_treatment > 0 & input$p_treatment < 1)
  } else if (!is.null(input$mu_treatment)) {
    if (!is.null(input$mu_control)) {
      input$mu_treatment <- input$mu_control + margin
    } else {
      input$mu_treatment <- h0
    }
  } else if (!is.null(input$hazard_treatment)) {
    if (!is.null(input$hazard_control)) {
      # Effect is the log hazard ratio of treatment to control
      input$hazard_treatment <- input$hazard_control * exp(margin)
    } else {
      # Single-arm default as in survivalBACT
      if (h0 == 0) {
        h0 <- 0.5
      }

      # Cumulative hazard at EndofStudy for the piecewise hazard
      bounds     <- c(0, input$cutpoint, Inf)
      exposure   <- pmax(pmin(input$EndofStudy, bounds[-1]) - bounds[-length(bounds)], 0)
      cum_hazard <- sum(input$hazard_treatment * exposure)
      stopifnot(h0 > 0 & h0 < 1, cum_hazard > 0)

      # Scale the hazards so that S(EndofStudy) equals h0
      input$hazard_treatment <- input$hazard_treatment * -log(h0) / cum_hazard
    }
    stopifnot(all(input$hazard_treatment > 0))
  }

  input
}
