library(metaselection)
library(metadat)
library(psymetadata)
library(metafor)
library(tidyverse)
library(here)
library(future)

progressr::handlers(global = TRUE)
plan(multisession, workers = 10L)
R <- 1999L
set.seed(20260615)

#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-
# Prepare data for analysis

dat_ex <- steffens2020

dat_ex <- 
  dat_ex |>
  rename(esid = es_id, studyid = study_id) |>
  mutate(
    sei = sqrt(vi),
    tstat = yi / sei,
    p_onesided = 1 - pnorm(tstat)
  )

num_studies <- length(unique(dat_ex$studyid))
num_effects <- length(unique(dat_ex$esid))


funnel(
  x = dat_ex$yi,
  sei = dat_ex$sei,
  refline = 0,
  level = c(90,95,99),
  shade=c("white", "gray55", "gray75"),
  legend = TRUE
)

ggplot(dat_ex) + 
  aes(tstat) + 
  geom_vline(xintercept = qnorm(c(1e-5, 0.025, 0.5, 0.975, 1 - 1e-5))) + 
  geom_density(fill = "blue", alpha = 0.5) + 
  geom_rug()

beta_priors <- define_priors(
  beta_mean = 0,
  beta_precision = 1 / 16, 
  beta_L = 4,
  tau_mode = 0.2, 
  tau_alpha = 1,
  lambda_mode = c(0.5,1.0),
  lambda_precision = c(1 / 54, 2),
  lambda_L = c(4,2)
)

step_priors <- define_priors(
  beta_mean = 0,
  beta_precision = 1 / 16, 
  beta_L = 4,
  tau_mode = 0.2, 
  tau_alpha = 1,
  lambda_mode = 0.5,
  lambda_precision = 1 / 54,
  lambda_L = 4
)

#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-
# Fit summary models

# Unadjusted model

ex_unadj_mean <- rma.uni(
  data = dat_ex,
  yi = yi,
  sei = sei,
  method = "ML"
) |> 
  robust(cluster = studyid, clubSandwich = TRUE)



# Beta model

ex_adj_beta_mean <- selection_model(
  dat = dat_ex,
  yi = yi,
  sei = sei,
  cluster = studyid,
  priors = beta_priors,
  selection_type = "beta",
  steps = c(.025,.975),
  CI_type = "percentile",
  bootstrap = "two-stage",
  R = R
)


# One-step model

ex_adj_step3_mean <- selection_model(
  dat = dat_ex, 
  yi = yi,
  sei = sei,
  cluster = studyid,
  priors = step_priors,
  selection_type = "step",
  steps = 0.025,
  CI_type = "percentile",
  bootstrap = "two-stage",
  R = R
)


# Two-step model

ex_adj_step4_mean <- selection_model(
  dat = dat_ex, 
  yi = yi,
  sei = sei,
  cluster = studyid,
  priors = step_priors,
  selection_type = "step",
  steps = c(0.025, .5),
  CI_type = "percentile",
  bootstrap = "two-stage",
  R = R
)


#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-
# Fit moderation models

# Unadjusted model - moderator

ex_unadj_mod <- rma.uni(
  data = dat_ex,
  yi = yi,
  sei = sei,
  method = "ML",
  mods = ~ target.leader
) |>
  robust(cluster = studyid, clubSandwich = TRUE)


# Beta model - moderator

ex_adj_beta_mod <- selection_model(
  dat = dat_ex,
  yi = yi,
  sei = sei,
  cluster = studyid,
  mean_mods = ~ target.leader,
  priors = beta_priors,
  selection_type = "beta",
  steps = c(.025,.975),
  CI_type = "percentile",
  bootstrap = "two-stage",
  R = R
)


# One-step model - moderator

ex_adj_step3_mod <- selection_model(
  dat = dat_ex, 
  yi = yi,
  sei = sei,
  cluster = studyid,
  mean_mods = ~ target.leader,
  priors = step_priors,
  selection_type = "step",
  steps = 0.025,
  CI_type = "percentile",
  bootstrap = "two-stage",
  R = R
)


# Two-step model - moderator

ex_adj_step4_mod <- selection_model(
  dat = dat_ex, 
  yi = yi,
  sei = sei,
  cluster = studyid,
  mean_mods = ~ target.leader,
  priors = step_priors,
  selection_type = "step",
  steps = c(0.025, .5),
  CI_type = "percentile",
  bootstrap = "two-stage",
  R = R
)

plan(sequential)


#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-
# Threshold sensitivity analysis

p_select <- sort(c(10^(-(6:1)), 2.5 * 10^(-(6:1)), .5))
                 
threshold_sensitivity <- function(alpha1, alpha2 = 1 - alpha1) {
  
  mod_fit <- selection_model(
    dat = dat_ex,
    yi = yi,
    sei = sei,
    cluster = studyid,
    priors = beta_priors,
    selection_type = "beta",
    steps = c(alpha1, alpha2)
  )
  
  sel_wt <- mod_fit$predictions$weight_vec 
  W <- sum(1 / sel_wt)
  n <- length(sel_wt)
  wt <- 1 / sel_wt / W
  wt_min <- sel_wt[which.max(dat_ex$tstat)]

  sel_wt_select <- data.frame(
    p = p_select, 
    wt = selection_wts(mod_fit, pvals = p_select)$wt
  )
    
  wt_dat <- data.frame(
    esid = dat_ex$esid, 
    p_onesided = dat_ex$p_onesided,
    wt = wt
  )
  
  tibble(
    mu = mod_fit$predictions$mu,
    tau = sqrt(mod_fit$predictions$tausq),
    k_gen = wt_min * sum(1 / mod_fit$predictions$Ai),
    cll = mod_fit$ll,
    mod = list(mod_fit),
    sel_wts = list(sel_wt_select),
    wt_dat = list(wt_dat)
  )
}

sens_res <- 
  tibble(
    alpha1 = p_select[1:10]
  ) |>
  mutate(
    map_dfr(alpha1, threshold_sensitivity)
  )


#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-
# Save results for reporting

save(
  R,
  dat_ex,
  num_studies, num_effects, 
  ex_unadj_mean, 
  ex_adj_beta_mean,
  ex_adj_step3_mean,
  ex_adj_step4_mean,
  ex_unadj_mod,
  ex_adj_beta_mod,
  ex_adj_step3_mod,
  ex_adj_step4_mod,
  sens_res,
  file = here("research","beta-function-paper","empirical-example-fits.Rdata")
)
