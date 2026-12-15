dat <- r_meta(
  mean_smd = 0.2, # true mean of effect sizes
  tau = 0.2, # between-study heterogeneity
  omega = 0.05, # within-study heterogeneity
  m = 500, # number of studies in each meta analysis
  cor_mu = 0.5, # average correlation between outcomes
  cor_sd = 0.05, # sd correlation between outcomes
  n_ES_sim = n_ES_param(mean_N = 40, mean_ES = 3, min_N = 10), # distribution of sample sizes and number of outcomes
  censor_fun = step_count_fun(cut_val = .025, weight = 0.1, psi = 0.5), # censoring function
  m_multiplier = 2L,
  id_start = 0L,
  paste_ids = TRUE,
  include_sel_prob = TRUE
)


model <- selection_model(
  yi = d, 
  sei = sd_d,
  data = dat,
  cluster = studyid,
  selection_type = "step",
  steps = .025
)
