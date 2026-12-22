
#-------------------------------------------------------------------------------
# Source packages and functions
library(dplyr)
library(tidyr)
library(purrr)
library(tictoc)
library(metafor)
library(clubSandwich)
library(metaselection)
progressr::handlers(global = TRUE)

source("research/beta-function-simulations/1-estimation.R")
source("research/beta-function-simulations/2-performance-criteria.R")
source("research/beta-function-simulations/3-simulation-driver.R")

# debug(run_sim)
# debug(estimate_step_models)
tic()

check <-
  run_sim(
    iterations = 1L,
    mean_smd = 0.2,
    tau = 0.3,
    omega = sqrt(0.3^2 / 2),
    m = 15,
    cor_mu = 0.8,
    cor_sd = 0.05,
    delta_1 = 0.5,
    delta_2 = 0.5,
    step_models = c("3PSM","4PSM"),
    comparison_methods = "None",
    priors = "Weak",
    bootstrap = "two-stage",
    R_beta = c(49,99,199),
    summarize_performance = FALSE,
    seed = 20272762L
  )

toc()

true_params <- data.frame(
  param = c("beta", "gamma", "zeta1", "zeta2"),
  true_param = c(0.1, log(0.3^2), log(0.2), log(0.9))
)


check %>%
  merge(true_params) %>%
  calc_performance()


# debug(run_sim)
tic()

check <-
  run_sim(
    iterations = 20L,
    mean_smd = 0.0,
    tau = 0.05,
    omega = 0,
    m = 60,
    cor_mu = 0.4,
    cor_sd = 0.05,
    delta_1 = 0.20,
    delta_2 = 0.10,
    censor_fun = "step",
    step_models = c("3PSM","4PSM"),
    comparison_methods = "All",
    priors = "Weak",
    bootstrap = "none",
    R_beta = c(49,99,199,299,399),
    summarize_performance = FALSE,
    seed = 20250541L
  )

toc()

true_params <- data.frame(
  param = c("beta", "gamma", "zeta1", "zeta2"),
  true_param = c(0.1, log(0.3^2), log(0.2), log(0.1))
)


check %>%
  merge(true_params) %>%
  calc_performance()
