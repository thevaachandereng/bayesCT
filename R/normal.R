#' @title Normal distribution for Bayesian Adaptive trials
#'
#' @description Simulation of continuous (normally distributed) data for
#'   Bayesian adaptive trials with various inputs to control for power, sample
#'   size, type I error rate, etc.
#'
#' @param mu_treatment scalar. Mean outcome in the treatment arm.
#' @param sd_treatment scalar. Standard deviation of outcome in the treatment.
#' @param mu_control scalar. Mean outcome in the control arm.
#' @param sd_control scalar. Standard deviation of outcome in the control arm.
#'   arm.
#' @param mu0_treatment scalar. Mean of the historical treatment group.
#' @param sd0_treatment scalar. Standard deviation of the historical treatment
#'   group.
#' @param N0_treatment scalar. Number of observations of the historical
#'   treatment group.
#' @param mu0_control scalar. Mean of the historical control group.
#' @param sd0_control scalar. Standard deviation of the historical control
#'   group.
#' @param N0_control scalar. Number of observations of the historical control
#'   group. The historical control data are not used in a one-arm design.
#' @param N_total scalar. Total sample size.
#' @param lambda vector. Enrollment rates across simulated enrollment times. See
#'   \code{\link{enrollment}} for more details.
#' @param lambda_time vector. Enrollment time(s) at which the enrollment rates
#'   change. Must be same length as lambda. See \code{\link{enrollment}} for
#'   more details.
#' @param interim_look vector. Sample size for each interim look. Note: the
#'   maximum sample size should not be included. A look is skipped, with a
#'   warning, if an arm has too few subjects with complete data to fit the model
#'   (none for binomial and fewer than two for normal outcomes).
#' @param EndofStudy scalar. Length of the study.
#' @param block scalar. Block size for generating the randomization schedule.
#' @param rand_ratio vector. Randomization allocation for the ratio of control
#'   to treatment. Integer values mapping the size of the block. See
#'   \code{\link{randomization}} for more details.
#' @param discount_function character. If incorporating historical data, specify
#'   the discount function. Currently supports the Weibull function
#'   (\code{discount_function = "weibull"}), the scaled-Weibull function
#'   (\code{discount_function = "scaledweibull"}), and the identity function
#'   (\code{discount_function = "identity"}). The scaled-Weibull discount
#'   function scales the output of the Weibull CDF to have a maximum value of 1.
#'   The identity discount function uses the posterior probability directly as
#'   the discount weight. Default value is \code{"identity"}. See
#'   \code{\link[bayesDP]{bdpnormal}} for more details.
#' @param alternative character. The string specifying the alternative
#'   hypothesis, must be one of \code{"greater"} (default), \code{"less"} or
#'   \code{"two-sided"}.
#' @param prop_loss_to_followup scalar. Overall proportion of subjects lost to
#'   follow-up.
#' @param h0 scalar. Threshold for the hypothesis test. In a two-arm trial, the
#'   margin for the difference in means between treatment and control. In a
#'   single-arm trial, the absolute benchmark (performance goal) for the
#'   treatment mean. Default is \code{h0 = 0}.
#' @param futility_prob scalar. Probability of stopping early for futility.
#' @param expected_success_prob scalar. Probability of stopping early for
#'   success.
#' @param prob_ha scalar. Probability of alternative hypothesis.
#' @param N_impute scalar. Number of imputations for Monte Carlo simulation of
#'   missing data.
#' @param number_mcmc scalar. Number of Markov Chain Monte Carlo draws in
#'   sampling posterior.
#' @param alpha_max scalar. Maximum weight the discount function can apply.
#'   Default is 1. For a two-arm trial, users may specify a vector of two values
#'   where the first value is used to weight the historical treatment group and
#'   the second value is used to weight the historical control group.
#' @param fix_alpha logical. Fix alpha at alpha_max? Default value is FALSE.
#' @param weibull_scale scalar. Scale parameter of the Weibull discount function
#'   used to compute alpha, the weight parameter of the historical data. Default
#'   value is 0.135. For a two-arm trial, users may specify a vector of two
#'   values where the first value is used to estimate the weight of the
#'   historical treatment group and the second value is used to estimate the
#'   weight of the historical control group. Not used when
#'   \code{discount_function = "identity"}.
#' @param weibull_shape scalar. Shape parameter of the Weibull discount function
#'   used to compute alpha, the weight parameter of the historical data. Default
#'   value is 3. For a two-arm trial, users may specify a vector of two values
#'   where the first value is used to estimate the weight of the historical
#'   treatment group and the second value is used to estimate the weight of the
#'   historical control group. Not used when \code{discount_function =
#'   "identity"}.
#' @param method character. Analysis method with respect to estimation of the
#'   weight parameter alpha. Default method \code{"fixed"} estimates alpha once
#'   and holds it fixed throughout the analysis. Alternate value \code{"mc"}
#'   estimates alpha for each Monte Carlo iteration. See the
#'   \code{\link[bayesDP]{bdpnormal}} vignette \cr
#'   \code{vignette("bdpnormal-vignette", package="bayesDP")} for more
#'   details.
#'
#' @return A list of output for a single trial simulation:
#' \describe{
#'   \item{\code{mu_treatment}}{
#'     scalar. The input parameter of mean value of the outcome in the
#'     treatment group.}
#'   \item{\code{p_control}}{
#'     scalar. The input parameter of mean value of the outcome in the
#'     control group.}
#'   \item{\code{sd_treatment}}{
#'     scalar. The input parameter of standard deviation of the outcome
#'     in the control group.}
#'   \item{\code{sd_control}}{
#'     scalar. The input parameter of standard deviation of the outcome
#'     in the control group.}
#'   \item{\code{prob_of_accepting_alternative}}{
#'     scalar. The input parameter of probability threshold of accepting the
#'     alternative.}
#'   \item{\code{margin}}{
#'     scalar. The margin input value of difference between mean estimate
#'     of treatment and mean estimate of the control.}
#'   \item{\code{alternative}}{
#'     character. The input parameter of alternative hypothesis.}
#'   \item{\code{interim_look}}{
#'     vector. The sample size for each interim look.}
#'   \item{\code{N_treatment}}{
#'     scalar. The number of patients in the experimental group who completed
#'     the trial and had no loss to follow-up.}
#'   \item{\code{N_control}}{
#'     scalar. The number of patients in the control group who completed the
#'     trial and had no loss to follow-up.}
#'   \item{\code{N_enrolled}}{
#'     vector. The number of patients enrolled in the trial (sum of control
#'     and experimental group for each simulation).}
#'   \item{\code{N_complete}}{
#'     scalar. The number of patients who completed the trial and had no
#'     loss to follow-up.}
#'   \item{\code{post_prob_accept_alternative}}{
#'     vector. The final probability of accepting the alternative
#'     hypothesis after the analysis is done.}
#'   \item{\code{est_final}}{
#'     scalar. The final estimate of the difference in posterior estimate of
#'     treatment and posterior estimate of the control group.}
#'   \item{\code{stop_futility}}{
#'     scalar. Did the trial stop for futility at an interim look? 1 for yes
#'     and 0 for no.}
#'   \item{\code{stop_expected_success}}{
#'     scalar. Did the trial stop for expected success at an interim look? 1 for
#'     yes and 0 for no.}
#'   \item{\code{est_interim}}{
#'     scalar. The interim estimate of the difference in posterior estimate of
#'     treatment and posterior estimate of the control group, or NA if all
#'     interim looks are skipped.}
#' }
#'
#' @importFrom stats rnorm lm sd
#' @importFrom dplyr mutate filter group_by bind_rows select n
#' @importFrom bayesDP bdpnormal
#'
#' @export normalBACT

normalBACT <- function(
  mu_treatment,
  sd_treatment,
  mu_control            = NULL,
  sd_control            = NULL,
  mu0_treatment         = NULL,
  sd0_treatment         = NULL,
  N0_treatment          = NULL,
  mu0_control           = NULL,
  sd0_control           = NULL,
  N0_control            = NULL,
  N_total,
  lambda                = 0.3,
  lambda_time           = NULL,
  interim_look          = NULL,
  EndofStudy,
  block                 = 2,            # Block size for randomization
  rand_ratio            = c(1, 1),      # Randomization ratio in control to treatment (default 1:1)
  discount_function     = "identity",   # Discount_function used in sampling
  alternative           = "greater",    # The alternative hypothesis (either two-sided, greater, less)
  prop_loss_to_followup = 0.15,         # Proportion of loss in data
  h0                    = 0,            # Null hypothesis value
  futility_prob         = 0.05,         # Futility probability
  expected_success_prob = 0.9,          # Expected success probability
  prob_ha               = 0.95,         # Posterior probability of accepting alternative hypothesis
  N_impute              = 10,           # Number of imputation simulations for predictive distribution
  number_mcmc           = 10000,        # Number of posterior sampling
  alpha_max             = 1,            # Max weight on incorporating historical data
  fix_alpha             = FALSE,        # Fix alpha set weight of historical data to alpha_max
  weibull_scale         = 0.135,        # Weibull parameter
  weibull_shape         = 3,            # Weibull parameter
  method                = "fixed"
) {

  # Checking inputs
  stopifnot((is.finite(mu_treatment) & sd_treatment > 0),
            (is.null(mu_control) || (is.finite(mu_control) & sd_control > 0)),
            all(N_total > interim_look), length(lambda) == (length(lambda_time) + 1),
            EndofStudy > 0, block %% sum(rand_ratio)  == 0,
            (prop_loss_to_followup >= 0 & prop_loss_to_followup < 0.75),
            (futility_prob < 0.20 & futility_prob >= 0),
            (expected_success_prob > 0.70 & expected_success_prob <= 1),
            (prob_ha > 0.70 & prob_ha < 1),
            N_impute > 0)

  # Historical data for control group are not used in a one-arm design
  if (is.null(mu_control) &
      (!is.null(mu0_control) | !is.null(sd0_control) | !is.null(N0_control))) {
    warning("The historical control data are not used in a one-arm design!")
    mu0_control <- NULL
    sd0_control <- NULL
    N0_control  <- NULL
  }

  # Checking if alternative is right
  if (alternative != "two-sided" & alternative != "greater" & alternative != "less") {
    stop("The input for alternative is wrong!")
  }

  # Checking if N_impute is <= number_mcmc
  if (N_impute > number_mcmc) {
    stop("The number of imputations must not be greater than the number of MCMC draws!")
  }

  # Assigning interim look and final look
  analysis_at_enrollnumber <- c(interim_look, N_total)

  # Assignment of enrollment based on the enrollment function
  enrollment <- enrollment(param = lambda, N_total = N_total, time = lambda_time)

  # Simulating group and treatment group assignment
  if (!is.null(mu_control)) {
    group <- randomization(N_total = N_total, block = block, allocation = rand_ratio)
  } else {
    group <- rep(1, N_total)
  }

  # Simulate normal outcome
  if (!is.null(mu_control)) {
    sim <- rnorm(N_total, mean = group * mu_treatment + (1 - group) * mu_control,
                 sd = group * sd_treatment + (1 - group) * sd_control)
    # Dividing treatment and control
    control <- sim[group == 0]
  } else {
    sim <- rnorm(N_total, mean = mu_treatment, sd = sd_treatment)
  }
  treatment <- sim[group == 1]

  # Simulate loss to follow-up
  n_loss_to_fu <- ceiling(prop_loss_to_followup * N_total)
  loss_to_fu <- rep(FALSE, N_total)
  loss_to_fu[sample(1:N_total, n_loss_to_fu)] <- TRUE

  # Creating a new data.frame for all the variables
  data_total <- data.frame(
    Y          = sim,
    treatment  = group,
    enrollment = enrollment,
    id         = 1:N_total,
    loss_to_fu = loss_to_fu)

  # Assigning stop_futility and expected success
  stop_futility         <- 0
  stop_expected_success <- 0

  # Assigning stage trial stopped and interim fit given all looks are skipped
  stage_trial_stopped <- N_total
  post                <- NULL

  if (length(analysis_at_enrollnumber) > 1) {
    for(i in 1:(length(analysis_at_enrollnumber) - 1)) {

      # Analysis at the `analysis_at_enrollnumber` look:
      # Indicators for subject type:
      # - subject_enrolled:        subject has data present in the current look
      # - subject_impute_success:  subject has data present in the current look but has not
      #                            reached end of study, needs imputation; or subject is
      #                            loss to follow-up, left out of the predictions
      # - subject_impute_futility: subject has no data present in the current look;
      #                            needs imputation
      data_interim <- data_total %>%
        mutate(
          subject_enrolled = id <= analysis_at_enrollnumber[i],
          subject_impute_futility = !subject_enrolled,
          subject_impute_success = (enrollment[analysis_at_enrollnumber[i]] - enrollment <= EndofStudy & subject_enrolled) |
            (subject_enrolled & loss_to_fu)
        )

      # Carry out interim analysis on patients with complete data only
      # - set-up `new data` data frame
      data <- data_interim %>%
        filter(subject_enrolled,
               !subject_impute_success)

      # Skip the look if an arm does not have two subjects with complete data
      N_arm <- sum(data$treatment == 1)
      if (!is.null(mu_control)) {
        N_arm <- c(N_arm, sum(data$treatment == 0))
      }
      if (any(N_arm < 2)) {
        warning("The interim look at ", analysis_at_enrollnumber[i],
                " subjects is skipped, as an arm has fewer than two subjects with complete data!")
        next
      }

      # MLE of data at interim analysis
      #MLE_int <- lm(Y ~ treatment, data = data)

      # Assigning input for control arm given it is a single or double arm
      if (!is.null(mu_control)) {
        mu_c <- mean(data$Y[data$treatment == 0])
        sd_c <- sd(data$Y[data$treatment == 0])
        N_c  <- length(data$Y[data$treatment == 0])
      } else {
        mu_c <- NULL
        sd_c <- NULL
        N_c  <- NULL
      }

      # Analyze data using discount function via bdpnormal
      post <- bdpnormal(mu_t              = mean(data$Y[data$treatment == 1]),
                        sigma_t           = sd(data$Y[data$treatment == 1]),
                        N_t               = length(data$Y[data$treatment == 1]),
                        mu_c              = mu_c,
                        sigma_c           = sd_c,
                        N_c               = N_c,
                        mu0_t             = mu0_treatment,
                        sigma0_t          = sd0_treatment,
                        N0_t              = N0_treatment,
                        mu0_c             = mu0_control,
                        sigma0_c          = sd0_control,
                        N0_c              = N0_control,
                        number_mcmc       = number_mcmc,
                        discount_function = discount_function,
                        alpha_max         = alpha_max,
                        fix_alpha         = fix_alpha,
                        weibull_scale     = weibull_scale,
                        weibull_shape     = weibull_shape,
                        method            = method)

      # Imputation phase futility and expected success - initialize counters
      # for the current imputation phase
      futility_test         <- 0
      expected_success_test <- 0

      # Sub-sample values from posterior to use for imputation stage
      # - mean and per-subject outcome variance from the same posterior draw
      id_impute <- sample(1:number_mcmc, N_impute)
      mu_treatment_imp <- post$posterior_treatment$posterior_mu[id_impute]
      sd_treatment_imp <- sqrt(post$posterior_treatment$posterior_flat_sigma2[id_impute])
      if (!is.null(mu_control)) {
        mu_control_imp <- post$posterior_control$posterior_mu[id_impute]
        sd_control_imp <- sqrt(post$posterior_control$posterior_flat_sigma2[id_impute])
      } else {
        mu_control_imp <- NULL
        sd_control_imp <- NULL
      }

      for (j in 1:N_impute) {
        ##########################################################################
        ### Expected success computations
        ##########################################################################

        # Imputing the success for control group
        data_control_success_impute <- data_interim %>%
          filter(treatment == 0) %>%
          mutate(Y_impute = ifelse(subject_impute_success & subject_enrolled,
                                   rnorm(n(), mu_control_imp[j], sd_control_imp[j]),
                                   Y))

        # Imputing success for treatment group
        data_treatment_success_impute <- data_interim %>%
          filter(treatment == 1) %>%
          mutate(Y_impute = ifelse(subject_impute_success & subject_enrolled,
                                   rnorm(n(), mu_treatment_imp[j], sd_treatment_imp[j]),
                                   Y))

        # Combine the treatment and control imputed datasets
        data_success_impute <- bind_rows(data_control_success_impute,
                                         data_treatment_success_impute) %>%
          mutate(Y = Y_impute) %>%
          select(-Y_impute)

        # Create enrolled subject data frame for discount function analysis
        # - Subset out patients loss to follow-up, as in the final analysis
        data <- data_success_impute %>%
          filter(subject_enrolled,
                 !loss_to_fu)

        # Assigning input for control arm given it is a single or double arm
        if (!is.null(mu_control)) {
          mu_c  <- mean(data$Y[data$treatment == 0])
          sd_c  <- sd(data$Y[data$treatment == 0])
          N_c   <- length(data$Y[data$treatment == 0])
        } else {
          mu_c  <- NULL
          sd_c  <- NULL
          N_c   <- NULL
        }

        # Analyze complete+imputed data using discount function via bdpnormal
        post_imp <- bdpnormal(mu_t              = mean(data$Y[data$treatment == 1]),
                              sigma_t           = sd(data$Y[data$treatment == 1]),
                              N_t               = length(data$Y[data$treatment == 1]),
                              mu_c              = mu_c,
                              sigma_c           = sd_c,
                              N_c               = N_c,
                              mu0_t             = mu0_treatment,
                              sigma0_t          = sd0_treatment,
                              N0_t              = N0_treatment,
                              mu0_c             = mu0_control,
                              sigma0_c          = sd0_control,
                              N0_c              = N0_control,
                              number_mcmc       = number_mcmc,
                              discount_function = discount_function,
                              alpha_max         = alpha_max,
                              fix_alpha         = fix_alpha,
                              weibull_scale     = weibull_scale,
                              weibull_shape     = weibull_shape,
                              method            = method)

        # Estimation of the posterior effect for difference between test and
        # control. If expected success, add 1 to the counter.

        if (!is.null(mu_control)) {
          if (alternative == "two-sided") {
            effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
            success <- max(c(mean(effect_imp > h0), mean(-effect_imp > h0)))
          } else if (alternative == "greater") {
            effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
            success <- mean(effect_imp > h0)
          } else {
            effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
            success <- mean(-effect_imp > h0)
          }
        } else {
          effect_imp <- post_imp$posterior_treatment$posterior_mu
          if (alternative == "two-sided") {
            success <- max(c(mean(effect_imp > h0), mean(effect_imp < h0)))
          } else if (alternative == "greater") {
            success <- mean(effect_imp > h0)
          } else {
            success <- mean(effect_imp < h0)
          }
        }

        if (success > prob_ha) {
          expected_success_test <- expected_success_test + 1
        }

        ##########################################################################
        ### Futility computations
        ##########################################################################

        # For patients not enrolled, impute the outcome
        data_control_futility_impute <- data_success_impute %>%
          filter(treatment == 0) %>%
          mutate(Y_impute = ifelse(subject_impute_futility,
                                   rnorm(n(), mu_control_imp[j], sd_control_imp[j]),
                                   Y))

        data_treatment_futility_impute <- data_success_impute %>%
          filter(treatment == 1) %>%
          mutate(Y_impute = ifelse(subject_impute_futility,
                                   rnorm(n(), mu_treatment_imp[j], sd_treatment_imp[j]),
                                   Y))

        # Combine the treatment and control imputed datasets
        data_futility_impute <- bind_rows(data_control_futility_impute,
                                          data_treatment_futility_impute) %>%
          mutate(Y = Y_impute) %>%
          select(-Y_impute)

        # Create enrolled subject data frame for discount function analysis
        # - Subset out patients loss to follow-up, as in the final analysis
        data <- data_futility_impute %>%
          filter(!loss_to_fu)

        # assigning input for control arm given it is a single or double arm
        if (!is.null(mu_control)) {
          mu_c  <- mean(data$Y[data$treatment == 0])
          sd_c  <- sd(data$Y[data$treatment == 0])
          N_c   <- length(data$Y[data$treatment == 0])
        } else {
          mu_c  <- NULL
          sd_c  <- NULL
          N_c   <- NULL
        }

        # Analyze complete+imputed data using discount function via bdpnormal
        post_imp <- bdpnormal(mu_t              = mean(data$Y[data$treatment == 1]),
                              sigma_t           = sd(data$Y[data$treatment == 1]),
                              N_t               = length(data$Y[data$treatment == 1]),
                              mu_c              = mu_c,
                              sigma_c           = sd_c,
                              N_c               = N_c,
                              mu0_t             = mu0_treatment,
                              sigma0_t          = sd0_treatment,
                              N0_t              = N0_treatment,
                              mu0_c             = mu0_control,
                              sigma0_c          = sd0_control,
                              N0_c              = N0_control,
                              number_mcmc       = number_mcmc,
                              discount_function = discount_function,
                              alpha_max         = alpha_max,
                              fix_alpha         = fix_alpha,
                              weibull_scale     = weibull_scale,
                              weibull_shape     = weibull_shape,
                              method            = method)

        # Estimation of the posterior effect for difference between test and control
        if (!is.null(mu_control)) {
          if (alternative == "two-sided") {
            effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
            success <- max(c(mean(effect_imp > h0), mean(-effect_imp > h0)))
          } else if (alternative == "greater") {
            effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
            success <- mean(effect_imp > h0)
          } else {
            effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
            success <- mean(-effect_imp > h0)
          }
        } else {
          effect_imp <- post_imp$posterior_treatment$posterior_mu
          if (alternative == "two-sided") {
            success <- max(c(mean(effect_imp > h0), mean(effect_imp < h0)))
          } else if (alternative == "greater") {
            success <- mean(effect_imp > h0)
          } else {
            success <- mean(effect_imp < h0)
          }
        }

        # Increase futility counter by 1 if P(effect_imp < h0) > ha
        if (success > prob_ha) {
          futility_test <- futility_test + 1
        }

      }

      # Test if expected success criteria met
      if (expected_success_test / N_impute > expected_success_prob) {
        stop_expected_success <- 1
        stage_trial_stopped   <- analysis_at_enrollnumber[i]
        break
      }

      # Test if futility success criteria is met
      if (futility_test / N_impute < futility_prob) {
        stop_futility       <- 1
        stage_trial_stopped <- analysis_at_enrollnumber[i]
        break
      }


      # Stop study if at last interim look
      if (analysis_at_enrollnumber[i + 1] == N_total) {
        stage_trial_stopped <- analysis_at_enrollnumber[i + 1]
        break
      }

    }

    ##############################################################################
    ### Final analysis
    ##############################################################################

    # Estimation of the posterior of the difference
    if (is.null(post)) {
      effect_int <- NA
    } else if (!is.null(mu_control)) {
      if (alternative == "two-sided") {
        effect_int <- post$posterior_treatment$posterior_mu - post$posterior_control$posterior_mu
      } else if (alternative == "greater") {
        effect_int <- post$posterior_treatment$posterior_mu - post$posterior_control$posterior_mu
      } else {
        effect_int <- post$posterior_treatment$posterior_mu - post$posterior_control$posterior_mu
      }
    } else {
      effect_int <- post$posterior_treatment$posterior_mu
    }

    # Number of patients enrolled at trial stop
    N_enrolled <- nrow(data_interim[data_interim$id <= stage_trial_stopped, ])
  } else {
    # Assigning stage trial stopped given no interim look
    N_enrolled            <- N_total
    stage_trial_stopped   <- N_total
    stop_futility         <- 0
    stop_expected_success <- 0
  }

  # All patients that have made it to the end of study
  # - Subset out patients loss to follow-up
  data_final <- data_total %>%
    filter(id <= stage_trial_stopped,
           !loss_to_fu)

  # Compute the final MLE for the complete data using GLM function
  # MLE <- lm(Y ~ treatment, data = data_final)

  # Assigning input for control arm given it is a single or double arm
  if (!is.null(mu_control)) {
    mu_c  <- mean(data_final$Y[data_final$treatment == 0])
    sd_c  <- sd(data_final$Y[data_final$treatment == 0])
    N_c   <- length(data_final$Y[data_final$treatment == 0])
  } else {
    mu_c  <- NULL
    sd_c  <- NULL
    N_c   <- NULL
  }

  # Analyze complete data using discount function via bdpnormal
  post_final <- bdpnormal(mu_t              = mean(data_final$Y[data_final$treatment == 1]),
                          sigma_t           = sd(data_final$Y[data_final$treatment == 1]),
                          N_t               = length(data_final$Y[data_final$treatment == 1]),
                          mu_c              = mu_c,
                          sigma_c           = sd_c,
                          N_c               = N_c,
                          mu0_t             = mu0_treatment,
                          sigma0_t          = sd0_treatment,
                          N0_t              = N0_treatment,
                          mu0_c             = mu0_control,
                          sigma0_c          = sd0_control,
                          N0_c              = N0_control,
                          discount_function = discount_function,
                          number_mcmc       = number_mcmc,
                          alpha_max         = alpha_max,
                          fix_alpha         = fix_alpha,
                          weibull_scale     = weibull_scale,
                          weibull_shape     = weibull_shape,
                          method            = method)

  ##############################################################################
  ### Summary at the interim analysis
  ##############################################################################

  # Posterior effect size: test vs. control or treatment itself
  if (!is.null(mu_control)) {
    if (alternative == "two-sided") {
      effect <- post_final$posterior_treatment$posterior_mu - post_final$posterior_control$posterior_mu
      post_paa <- max(c(mean(effect > h0), mean(-effect > h0)))
    } else if (alternative == "greater") {
      effect <- post_final$posterior_treatment$posterior_mu - post_final$posterior_control$posterior_mu
      post_paa <- mean(effect > h0)
    } else {
      effect <- post_final$posterior_treatment$posterior_mu - post_final$posterior_control$posterior_mu
      post_paa <- mean(-effect > h0)
    }
  } else {
    effect <- post_final$posterior_treatment$posterior_mu
    if (alternative == "two-sided") {
      post_paa <- max(c(mean(effect > h0), mean(effect < h0)))
    } else if (alternative == "greater") {
      post_paa <- mean(effect > h0)
    } else {
      post_paa <- mean(effect < h0)
    }
  }

  N_treatment <- sum(data_final$treatment)  # Total sample size analyzed - test group
  N_control   <- sum(!data_final$treatment) # Total sample size analyzed - control group

  # Output
  results_list <- list(
    mu_treatment                  = mu_treatment,             # Mean of treatment in normal
    mu_control                    = mu_control,               # Mean of control in normal
    sd_treatment                  = sd_treatment,             # SD of treatment in normal
    sd_control                    = sd_control,               # SD of control in normal
    prob_of_accepting_alternative = prob_ha,
    margin                        = h0,                       # Margin for error
    alternative                   = alternative,              # Alternative hypothesis
    interim_look                  = interim_look,             # Print interim looks
    N_treatment                   = N_treatment,
    N_control                     = N_control,
    N_complete                    = N_treatment + N_control,
    N_enrolled                    = N_enrolled,               # Total sample size enrolled when trial stopped
    N_max                         = N_total, 				          # Total potential sample size
    post_prob_accept_alternative  = post_paa,                 # Posterior probability that alternative hypothesis is true
    est_final                     = mean(effect),             # Posterior Mean of treatment effect
    stop_futility                 = stop_futility,            # Did the trial stop for futility?
    stop_expected_success         = stop_expected_success     # Did the trial stop for expected success?
    #MLE_est                      = MLE$coe[2],               # Treatment effect using MLE
    #MLE_est_interim              = MLE_int$coe[2]            # Treatment effect using MLE at interim analysis
  )

  if (length(analysis_at_enrollnumber) > 1) {
    results_list <- c(results_list,
                      est_interim = mean(effect_int)) # Posterior Mean of treatment effect at interim analysis
  }

  # Return results
  results_list

}


## Quiets concerns of R CMD check re: the .'s that appear in pipelines
if (getRversion() >= "2.15.1") utils::globalVariables(c("Y", "Y_impute", "id", "subject_enrolled",
                                                        "subject_impute_success", "subject_impute_futility"))


#' @title Parameters for treatment and control in continuous (normally
#'   distributed) data case
#'
#' @description Wrapper function for mean and standard deviation with continuous
#'   (normally distributed) outcome.
#'
#' @param mu_control numeric. The mean for the control group.
#' @param sd_control numeric. The standard deviation for the control group.
#' @param mu_treatment numeric. The mean for the treatment group.
#' @param sd_treatment numeric. The standard deviation for the treatment group.
#' @param .data NULL. Stores the normal data for analysis. Should not be edited
#'   by the user.
#'
#' @return A list with means and standard deviations for control and treatment
#'   groups.
#'
#' @examples
#' normal_outcome(mu_control = 12, mu_treatment = 8,
#'                sd_treatment = 2.2, sd_control = 1.6)
#'
#' @export normal_outcome

normal_outcome <- function(mu_control = NULL, sd_control = NULL, mu_treatment = NULL,
                           sd_treatment = NULL, .data = NULL) {
  .data$mu_control   <- mu_control
  .data$sd_control   <- sd_control
  .data$mu_treatment <- mu_treatment
  .data$sd_treatment <- sd_treatment
  .data
}


#' @title Historical data for normal distribution
#'
#' @description Wrapper function for historical data from continuous (normally
#'   distributed) outcome.
#'
#' @inheritParams normalBACT
#' @param .data NULL. Stores the normal data for analysis. Should not
#'   be edited by the user.
#'
#' @return A list with historical data for control and treatment group with the
#'   discount function.
#'
#' @examples
#' historical_normal(mu0_treatment = 15, sd0_treatment = 2, N0_treatment = 10,
#'                   mu0_control = 17, sd0_control = 3, N0_control = 20)
#'
#' @export historical_normal

historical_normal <- function(mu0_treatment     = NULL,
                              sd0_treatment     = NULL,
                              N0_treatment      = NULL,
                              mu0_control       = NULL,
                              sd0_control       = NULL,
                              N0_control        = NULL,
                              discount_function = "identity",
                              alpha_max         = 1,            # Max weight on incorporating historical data
                              fix_alpha         = FALSE,        # Fix alpha set weight of historical data to alpha_max
                              weibull_scale     = 0.135,        # Weibull parameter
                              weibull_shape     = 3,            # Weibull parameter
                              method            = "fixed",
                              .data             = NULL) {
  .data$mu0_treatment       <- mu0_treatment
  .data$sd0_treatment       <- sd0_treatment
  .data$N0_treatment        <- N0_treatment
  .data$mu0_control         <- mu0_control
  .data$sd0_control         <- sd0_control
  .data$N0_control          <- N0_control
  .data$discount_function   <- discount_function
  .data$alpha_max           <- alpha_max
  .data$fix_alpha           <- fix_alpha
  .data$weibull_scale       <- weibull_scale
  .data$weibull_shape       <- weibull_shape
  .data$method              <- method
  .data
}


#' @title Analyzing Bayesian trial for continuous (normally distributed) data
#'
#' @description Function to analyze Bayesian trial for continuous (normally
#'   distributed) data, which allows early stopping and incorporation of
#'   historical data using the discount function approach.
#'
#' @inheritParams normalBACT
#' @param treatment vector. Treatment assignment for patients, 1 for treatment
#'   group and 0 for control group.
#' @param outcome vector. Normal outcome of the trial.
#' @param complete vector. Same length as treatment and outcome variable, 1
#'   for complete outcome, 0 for an outcome not observed, as the subject is still
#'   in follow-up or lost to follow-up. If complete is NULL, all subjects not lost
#'   to follow-up are assumed to be complete.
#' @param N_max_treatment integer. Maximum allowable sample size for the
#'   treatment arm (including the currently enrolled subjects). Default is NULL,
#'   meaning the enrollment of the arm is complete.
#' @param N_max_control integer. Maximum allowable sample size for the control
#'   arm (including the currently enrolled subjects). Default is NULL, meaning
#'   the enrollment of the arm is complete.
#' @param loss_to_fu vector. Same length as treatment and outcome variable, 1
#'   for loss to follow-up, 0 otherwise. The subjects lost to follow-up are left
#'   out of the predictions, as their outcome will not be observed. Default is
#'   NULL, meaning no subject is lost to follow-up and the outcomes of all
#'   subjects who are not complete are imputed.
#'
#' @details If the enrollment size is at the final sample size, i.e. the maximum
#'   allowable sample size for the trial, then this function is not of practical
#'   use since there is no opportunity to stop trial enrollment. In such a case,
#'   it is expected that the follow-up will be conducted per the study protocol
#'   and a final analysis made.
#'
#'   The predictions for \code{stop_futility} and \code{stop_expected_success}
#'   assume that the subjects still in follow-up and the subjects not yet enrolled
#'   will not be lost to follow-up.
#'
#'   The function stops with an error if an arm has fewer than two subjects with
#'   complete data, even if historical data are given for the arm.
#'
#' @importFrom stats rnorm lm
#' @importFrom dplyr mutate filter group_by bind_rows select n summarize
#' @importFrom bayesDP bdpnormal
#'
#' @return A list of output for the analysis of Bayesian trial for normal mean:
#'
#' \describe{
#'   \item{\code{prob_of_accepting_alternative}}{
#'     scalar. The input parameter of probability of accepting the alternative.}
#'   \item{\code{margin}}{
#'     scalar. The margin input value of difference between mean estimate of treatment
#'      and mean estimate of the control.}
#'   \item{\code{alternative}}{
#'     character. The input parameter of alternative hypothesis.}
#'   \item{\code{N_treatment}}{
#'     scalar. The number of patients in the experimental group with a complete
#'     outcome.}
#'   \item{\code{N_control}}{
#'     scalar. The number of patients in the control group with a complete
#'     outcome.}
#'   \item{\code{N_enrolled}}{
#'     vector. The number of patients enrolled in the trial (sum of control
#'     and experimental group for each simulation).}
#'   \item{\code{N_complete}}{
#'     scalar. The number of patients who completed the trial and had no
#'     loss to follow-up.}
#'   \item{\code{N_max_treatment}}{
#'     integer. Maximum allowable sample size for the treatment arm
#'     (including the currently enrolled subjects).}
#'   \item{\code{N_max_control}}{
#'     integer. Maximum allowable sample size for the control arm
#'     (including the currently enrolled subjects).}
#'   \item{\code{post_prob_accept_alternative}}{
#'     vector. The final probability of accepting the alternative
#'     hypothesis after the analysis is done.}
#'   \item{\code{est_final}}{
#'     scalar. The final estimate of the difference in posterior estimate of
#'     treatment and posterior estimate of the control group.}
#'   \item{\code{stop_futility}}{
#'     scalar. Did the trial stop for futility at the interim analysis? 1 for yes
#'     and 0 for no.}
#'   \item{\code{stop_expected_success}}{
#'     scalar. Did the trial stop for expected success at the interim analysis? 1
#'     for yes and 0 for no.}
#' }
#'
#' @export normal_analysis

normal_analysis <- function(
  treatment,
  outcome,
  complete              = NULL,
  N_max_treatment       = NULL,
  N_max_control         = NULL,
  mu0_treatment         = NULL,
  sd0_treatment         = NULL,
  N0_treatment          = NULL,
  mu0_control           = NULL,
  sd0_control           = NULL,
  N0_control            = NULL,
  alternative           = "greater",
  N_impute              = 100,
  h0                    = 0,
  number_mcmc           = 10000,
  prob_ha               = 0.95,
  futility_prob         = 0.10,
  expected_success_prob = 0.90,
  discount_function     = "identity",
  fix_alpha             = FALSE,
  alpha_max             = 1,
  weibull_scale         = 0.135,
  weibull_shape         = 3,
  method                = "fixed",
  loss_to_fu            = NULL
) {

  # Checking treatment
  if (length(treatment) != length(outcome) | !all(treatment %in% c(0, 1))) {
    stop("'treatment' must be a vector of 0 and 1 with the same length as 'outcome'!")
  }
  treatment <- as.integer(treatment == 1)

  # If 'loss_to_fu' is NULL, assume no subject is lost to follow-up
  if (is.null(loss_to_fu)) {
    loss_to_fu <- rep(0, length(outcome))
  }
  if (length(loss_to_fu) != length(outcome) | !all(loss_to_fu %in% c(0, 1))) {
    stop("'loss_to_fu' must be a vector of 0 and 1 with the same length as 'outcome'!")
  }
  loss_to_fu <- as.integer(loss_to_fu == 1)

  # If 'complete' is NULL, assume the data of the other subjects is complete
  if (is.null(complete)) {
    complete <- 1 - loss_to_fu
  }
  if (length(complete) != length(outcome) | !all(complete %in% c(0, 1))) {
    stop("'complete' must be a vector of 0 and 1 with the same length as 'outcome'!")
  }
  complete <- as.integer(complete == 1)
  if (any(complete == 1 & loss_to_fu == 1)) {
    stop("A subject lost to follow-up cannot have a complete outcome!")
  }

  # If the maximum of an arm is NULL, the enrollment of the arm is complete
  if (is.null(N_max_treatment)) {
    N_max_treatment <- sum(treatment == 1)
  }
  if (is.null(N_max_control)) {
    N_max_control <- sum(treatment == 0)
  }

  # Single arm, if no control subject is enrolled or still to enroll
  single_arm <- sum(treatment == 0) == 0 & N_max_control == 0

  # Historical data for control group are not used in a one-arm design
  if (single_arm &
      (!is.null(mu0_control) | !is.null(sd0_control) | !is.null(N0_control))) {
    warning("The historical control data are not used in a one-arm design!")
    mu0_control <- NULL
    sd0_control <- NULL
    N0_control  <- NULL
  }

  # Number of subjects still to enroll in each arm
  N_horizon_treatment <- N_max_treatment - sum(treatment == 1)
  N_horizon_control   <- N_max_control - sum(treatment == 0)
  N_horizon           <- N_horizon_treatment + N_horizon_control

  # Final analysis or interim?
  final_analysis <- N_horizon == 0
  if (N_horizon < 0 | (!final_analysis & min(N_horizon_treatment, N_horizon_control) < 0)) {
    stop("Number of enrolled subjects exceeds maximum defined in analysis plan!")
  }
  if (final_analysis) {
    message("Are you at the final sample size? There is no opportunity to stop enrollment.\n
            Consider setting N_max_treatment and/or N_max_control")
  }

  # Reading the data
  data_interim <- data.frame(cbind(treatment, outcome, complete, loss_to_fu))
  data_interim$subject_enrolled <- TRUE

  # Add additional subjects who will be enrolled under current design:
  # = N_max_treatment + N_max_control - number of subjects currently enrolled
  if (!final_analysis) {
    data_horizon <- data.frame(
      "treatment"        = c(rep(1, N_horizon_treatment), rep(0, N_horizon_control)),
      "outcome"          = rep(NA, N_horizon),
      "complete"         = rep(0, N_horizon),
      "loss_to_fu"       = rep(0, N_horizon),
      "subject_enrolled" = rep(FALSE, N_horizon)
    )
    data_interim <- rbind(data_interim, data_horizon)
  }

  # Indicators for subject type:
  # - subject_enrolled:        subject has data present in the current look
  # - subject_impute_success:  subject has data present in the current look but has not
  #                            reached end of study, needs imputation; or subject is
  #                            loss to follow-up, left out of the predictions
  # - subject_impute_futility: subject has no data present in the current look;
  data_interim <- data_interim %>%
    mutate(subject_impute_futility = !subject_enrolled,
           subject_impute_success = (complete == 0))

  data <- data_interim %>%
    filter(subject_enrolled,
           !subject_impute_success)

  # Stop if an arm does not have two subjects with complete data
  N_arm <- sum(data$treatment == 1)
  if (!single_arm) {
    N_arm <- c(N_arm, sum(data$treatment == 0))
  }
  if (any(N_arm < 2)) {
    stop("An arm has fewer than two subjects with complete data!")
  }

  summary <- data %>%
    group_by(treatment) %>%
    summarize(mu_outcome = mean(outcome),
              sd_outcome = sd(outcome))

  if (sum(data$treatment == 0) != 0) {
    mu_c <- mean(data$outcome[data$treatment == 0])
    sd_c <- sd(data$outcome[data$treatment == 0])
    N_c  <- length(data$outcome[data$treatment == 0])
  } else {
    mu_c <- NULL
    sd_c <- NULL
    N_c  <- NULL
  }

  # Analyze complete data using discount function via bdpnormal
  post <- bdpnormal(mu_t               = mean(data$outcome[data$treatment == 1]),
                     sigma_t           = sd(data$outcome[data$treatment == 1]),
                     N_t               = length(data$outcome[data$treatment == 1]),
                     mu_c              = mu_c,
                     sigma_c           = sd_c,
                     N_c               = N_c,
                     mu0_t             = mu0_treatment,
                     sigma0_t          = sd0_treatment,
                     N0_t              = N0_treatment,
                     mu0_c             = mu0_control,
                     sigma0_c          = sd0_control,
                     N0_c              = N0_control,
                     number_mcmc       = number_mcmc,
                     discount_function = discount_function,
                     alpha_max         = alpha_max,
                     fix_alpha         = fix_alpha,
                     weibull_scale     = weibull_scale,
                     weibull_shape     = weibull_shape,
                     method            = method)

  # Assigning stop_futility and expected success
  stop_futility         <- 0
  stop_expected_success <- 0
  futility_test         <- 0
  expected_success_test <- 0

  # Sub-sample values from posterior to use for imputation stage
  # - mean and per-subject outcome variance from the same posterior draw
  id_impute <- sample(1:number_mcmc, N_impute)
  mu_treatment_imp <- post$posterior_treatment$posterior_mu[id_impute]
  sd_treatment_imp <- sqrt(post$posterior_treatment$posterior_flat_sigma2[id_impute])
  if (sum(data$treatment == 0) != 0) {
    mu_control_imp <- post$posterior_control$posterior_mu[id_impute]
    sd_control_imp <- sqrt(post$posterior_control$posterior_flat_sigma2[id_impute])
  } else {
    mu_control_imp <- NULL
    sd_control_imp <- NULL
  }

  for (i in 1:N_impute) {
    ##########################################################################
    ### Expected success computations
    ##########################################################################

    # Imputing success for control group
    data_control_success_impute <- data_interim %>%
      filter(treatment == 0) %>%
      mutate(outcome_impute = ifelse(subject_impute_success & subject_enrolled,
                                     rnorm(n(), mu_control_imp[i], sd_control_imp[i]),
                                     outcome))

    # Imputing success for treatment group
    data_treatment_success_impute  <- data_interim %>%
      filter(treatment == 1) %>%
      mutate(outcome_impute = ifelse(subject_impute_success & subject_enrolled,
                                     rnorm(n(), mu_treatment_imp[i], sd_treatment_imp[i]),
                                     outcome))

    # Combine the treatment and control imputed datasets
    data_success_impute <- bind_rows(data_control_success_impute,
                                     data_treatment_success_impute) %>%
      mutate(outcome = outcome_impute) %>%
      select(-outcome_impute)

    # Create enrolled subject data frame for discount function analysis
    # - Subset out patients loss to follow-up, as in the final analysis
    data <- data_success_impute %>%
      filter(subject_enrolled,
             !loss_to_fu)

    # Assigning input for control arm given it is a single or double arm
    if (sum(data$treatment == 0) != 0) {
      mu_c <- mean(data$outcome[data$treatment == 0])
      sd_c <- sd(data$outcome[data$treatment == 0])
      N_c  <- length(data$outcome[data$treatment == 0])
    } else {
      mu_c <- NULL
      sd_c <- NULL
      N_c  <- NULL
    }

    # Analyze complete+imputed data using discount function via bdpnormal
    post_imp <- bdpnormal(mu_t              = mean(data$outcome[data$treatment == 1]),
                          sigma_t           = sd(data$outcome[data$treatment == 1]),
                          N_t               = length(data$outcome[data$treatment == 1]),
                          mu_c              = mu_c,
                          sigma_c           = sd_c,
                          N_c               = N_c,
                          mu0_t             = mu0_treatment,
                          sigma0_t          = sd0_treatment,
                          N0_t              = N0_treatment,
                          mu0_c             = mu0_control,
                          sigma0_c          = sd0_control,
                          N0_c              = N0_control,
                          number_mcmc       = number_mcmc,
                          discount_function = discount_function,
                          alpha_max         = alpha_max,
                          fix_alpha         = fix_alpha,
                          weibull_scale     = weibull_scale,
                          weibull_shape     = weibull_shape,
                          method            = method)

    if (sum(data$treatment == 0) != 0) {
      if (alternative == "two-sided") {
        effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
        success <- max(c(mean(effect_imp > h0), mean(-effect_imp > h0)))
      } else if (alternative == "greater") {
        effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
        success <- mean(effect_imp > h0)
      } else {
        effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
        success <- mean(-effect_imp > h0)
      }
    } else {
      effect_imp <- post_imp$posterior_treatment$posterior_mu
      if (alternative == "two-sided") {
        success <- max(c(mean(effect_imp > h0), mean(effect_imp < h0)))
      } else if (alternative == "greater") {
        success <- mean(effect_imp > h0)
      } else {
        success <- mean(effect_imp < h0)
      }
    }

    if (success > prob_ha) {
      expected_success_test <- expected_success_test + 1
    }

    ##########################################################################
    ### Futility computations
    ##########################################################################

    # For patients not enrolled, impute the outcome
    data_control_futility_impute <- data_success_impute %>%
      filter(treatment == 0) %>%
      mutate(outcome_impute = ifelse(subject_impute_futility,
                                     rnorm(n(), mu_control_imp[i], sd_control_imp[i]),
                                     outcome))

    data_treatment_futility_impute  <- data_success_impute %>%
      filter(treatment == 1) %>%
      mutate(outcome_impute = ifelse(subject_impute_futility,
                                     rnorm(n(), mu_treatment_imp[i], sd_treatment_imp[i]),
                                     outcome))

    # Combine the treatment and control imputed datasets
    data_futility_impute <- bind_rows(data_control_futility_impute,
                                      data_treatment_futility_impute) %>%
      mutate(outcome = outcome_impute) %>%
      select(-outcome_impute)

    # Create enrolled subject data frame for discount function analysis
    # - Subset out patients loss to follow-up, as in the final analysis
    data <- data_futility_impute %>%
      filter(!loss_to_fu)

    if (sum(data$treatment == 0) != 0) {
      mu_c <- mean(data$outcome[data$treatment == 0])
      sd_c <- sd(data$outcome[data$treatment == 0])
      N_c  <- length(data$outcome[data$treatment == 0])
    } else {
      mu_c <- NULL
      sd_c <- NULL
      N_c  <- NULL
    }

    # Analyze complete+imputed data using discount function via bdpnormal
    post_imp <- bdpnormal(mu_t              = mean(data$outcome[data$treatment == 1]),
                          sigma_t           = sd(data$outcome[data$treatment == 1]),
                          N_t               = length(data$outcome[data$treatment == 1]),
                          mu_c              = mu_c,
                          sigma_c           = sd_c,
                          N_c               = N_c,
                          mu0_t             = mu0_treatment,
                          sigma0_t          = sd0_treatment,
                          N0_t              = N0_treatment,
                          mu0_c             = mu0_control,
                          sigma0_c          = sd0_control,
                          N0_c              = N0_control,
                          number_mcmc       = number_mcmc,
                          discount_function = discount_function,
                          alpha_max         = alpha_max,
                          fix_alpha         = fix_alpha,
                          weibull_scale     = weibull_scale,
                          weibull_shape     = weibull_shape,
                          method            = method)

    if (sum(data$treatment == 0) != 0) {
      if (alternative == "two-sided") {
        effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
        success <- max(c(mean(effect_imp > h0), mean(-effect_imp > h0)))
      } else if (alternative == "greater") {
        effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
        success <- mean(effect_imp > h0)
      } else {
        effect_imp <- post_imp$posterior_treatment$posterior_mu - post_imp$posterior_control$posterior_mu
        success <- mean(-effect_imp > h0)
      }
    } else {
      effect_imp <- post_imp$posterior_treatment$posterior_mu
      if (alternative == "two-sided") {
        success <- max(c(mean(effect_imp > h0), mean(effect_imp < h0)))
      } else if (alternative == "greater") {
        success <- mean(effect_imp > h0)
      } else {
        success <- mean(effect_imp < h0)
      }
    }

    # Increase futility counter by 1 if P(effect_imp < h0) > ha
    if (success > prob_ha) {
      futility_test <- futility_test + 1
    }

  }

  # Test if futility success criteria is met
  if (futility_test / N_impute < futility_prob) {
    stop_futility <- 1
  }

  # Test if expected success criteria met
  if (expected_success_test / N_impute > expected_success_prob) {
    stop_expected_success <- 1
  }

  ##############################################################################
  ### Summary at the interim analysis
  ##############################################################################

  data <- data_interim %>%
    filter(subject_enrolled,
           !subject_impute_success)

  # Posterior effect size: test vs. control or treatment itself
  if (sum(data$treatment == 0) != 0) {
    if (alternative == "two-sided") {
      effect <- post$posterior_treatment$posterior_mu - post$posterior_control$posterior_mu
      post_paa <- max(c(mean(effect > h0), mean(-effect > h0)))
    } else if (alternative == "greater") {
      effect <- post$posterior_treatment$posterior_mu - post$posterior_control$posterior_mu
      post_paa <- mean(effect > h0)
    } else {
      effect <- post$posterior_treatment$posterior_mu - post$posterior_control$posterior_mu
      post_paa <- mean(-effect > h0)
    }
  } else {
    effect <- post$posterior_treatment$posterior_mu
    if (alternative == "two-sided") {
      post_paa <- max(c(mean(effect > h0), mean(effect < h0)))
    } else if (alternative == "greater") {
      post_paa <- mean(effect > h0)
    } else {
      post_paa <- mean(effect < h0)
    }
  }

  N_treatment  <- sum(data$treatment)  # Total sample size analyzed / evaluable - test group
  N_control    <- sum(!data$treatment) # Total sample size analyzed / evaluable - control group
  N_enrolled   <- sum(data_interim$subject_enrolled)

  # Output
  results_list <- list(
    prob_of_accepting_alternative = prob_ha,
    margin                        = h0,                       # Margin for error
    alternative                   = alternative,              # Alternative hypothesis
    N_treatment                   = N_treatment,
    N_control                     = N_control,
    N_complete                    = N_treatment + N_control,
    N_enrolled                    = N_enrolled,               # Total sample size enrolled when trial stopped
    N_max_treatment               = N_max_treatment,
    N_max_control                 = N_max_control,
    post_prob_accept_alternative  = post_paa,                 # Posterior probability that alternative hypothesis is true
    est_final                     = mean(effect),             # Posterior Mean of treatment effect
    stop_futility                 = stop_futility,            # Did the trial stop for futility?
    stop_expected_success         = stop_expected_success     # Did the trial stop for expected success?
    #MLE_est                      = MLE$coe[2],               # Treatment effect using MLE
    #MLE_est_interim              = MLE_int$coe[2]            # Treatment effect using MLE at interim analysis
  )

  return(results_list)

}


## Quiets concerns of R CMD check re: the .'s that appear in pipelines
if (getRversion() >= "2.15.1") utils::globalVariables(c("complete", "outcome", "outcome_impute", "id",
                                                        "futility", "treatment",
                                                        "subject_impute_success", "p_outcome"))


#' @title Data file for continuous (normally distributed) data analysis
#'
#' @description Wrapper function for data file in normal analysis.
#'
#' @param treatment vector. Treatment assignment for patients, 1 for treatment
#'   group and 0 for control group
#' @param outcome vector. Normal outcome of the trial.
#' @param complete vector. Same length as treatment and outcome variable, 1
#'   for complete outcome, 0 for an outcome not observed, as the subject is still
#'   in follow-up or lost to follow-up. If complete is NULL, all subjects not lost
#'   to follow-up are assumed to be complete.
#' @param .data NULL. Stores the normal data for analysis. Should not be edited
#'   by the user.
#' @param loss_to_fu vector. Same length as treatment and outcome variable, 1
#'   for loss to follow-up, 0 otherwise. The subjects lost to follow-up are left
#'   out of the predictions, as their outcome will not be observed. Default is
#'   NULL, meaning no subject is lost to follow-up and the outcomes of all
#'   subjects who are not complete are imputed.
#'
#' @return a list with treatment, outcome, complete and loss to follow-up vector
#'   with normal outcome.
#'
#' @export data_normal

data_normal <- function(treatment, outcome, complete, .data = NULL, loss_to_fu = NULL) {
  .data$treatment  <- treatment
  .data$outcome    <- outcome
  .data$complete   <- complete
  .data$loss_to_fu <- loss_to_fu
  .data
}
