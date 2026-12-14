#-----------------------------------------------------------
# Simulation Driver
#-----------------------------------------------------------

run_sim <- function(
  iterations, 
  mean_smd,
  tau,
  omega,
  m, 
  cor_mu,
  cor_sd, 
  delta_1, 
  delta_2,
  censor_fun = "beta",
  cut_vals = c(.025, .500),
  n_ES_dat = wwc_es,
  n_multiplier = 1,
  steps = c(.025, .975),
  mean_mods = NULL,
  var_mods = NULL,
  sel_mods = NULL,
  sel_zero_mods = NULL,
  priors = "None",
  vcov_type = "robust",
  conf_level = .95,
  step_models = c("3PSM","4PSM"),
  comparison_methods = "All",
  rho = cor_mu,
  seed = NULL,
  summarize_performance = TRUE,
  winz = Inf,
  bootstrap = "two-stage",
  CI_type = c("large-sample","basic","percentile","student","bias-corrected"),
  R_beta = c(49,99,199,299,399),
  retry_bootstrap = 3L,
  R_step = R_beta,
  ...
) {
  
  if (!is.null(seed)) set.seed(seed)
  
  require(metaselection)
  
  prior_spec_beta <- switch(
    priors, 
    "Flat" = NULL, 
    "Weak" = define_priors(
      beta_mean = 0,
      beta_precision = 1 / 16, 
      beta_L = 4,
      tau_mode = 0.2, 
      tau_alpha = 1,
      lambda_mode = c(0.5,1.0),
      lambda_precision = c(1 / 54, 2),
      lambda_L = c(4,2)
    )
  )
  
  prior_spec_step <- switch(
    priors, 
    "Flat" = NULL, 
    "Weak" = define_priors(
      beta_mean = 0,
      beta_precision = 1 / 16, 
      beta_L = 4,
      tau_mode = 0.2, 
      tau_alpha = 1,
      lambda_mode = 0.5,
      lambda_precision = 1 / 54,
      lambda_L = 4
    )
  )
  
  total_var <- tau^2 + omega^2
  true_params <- data.frame(
    param = c("beta", "gamma", "zeta1", "zeta2"),
    true_param = c(mean_smd, log(total_var), log(delta_1), log(delta_2))
  )
  
  if (censor_fun == "beta") {
    censor_fun_param <- beta_fun(delta_1 = delta_1, delta_2 = delta_2)
  } else if (censor_fun == "step") {
    censor_fun_param <- step_fun(cut_vals = cut_vals, weights = c(delta_1, delta_2))
  }
  
  n_ES_dat$n <- round(n_multiplier * n_ES_dat$n)
  n_ES_sim <- n_ES_empirical(n_ES_dat)
  
  
  results <-
    
    map_dfr(1:iterations, ~ {
      
      dat <- r_meta(mean_smd = mean_smd,
                    tau = tau,
                    omega = omega,
                    m = m,
                    cor_mu = cor_mu,
                    cor_sd = cor_sd,
                    censor_fun =  censor_fun_param,  
                    n_ES_sim = n_ES_sim)
      
      res_selection <- estimate_step_models(
        dat = dat,
        selection_type = "beta",
        steps = steps,
        mean_mods = mean_mods,
        var_mods = var_mods,
        sel_mods = sel_mods,
        sel_zero_mods = sel_zero_mods,
        priors = prior_spec_beta,
        vcov_type = vcov_type,
        conf_level = conf_level,
        bootstrap = bootstrap,
        CI_type = CI_type,
        R = R_beta,
        retry_bootstrap = retry_bootstrap
      ) %>%
        mutate(model = "beta")
      
      if ("3PSM" %in% step_models) {
        res_3PSM <- estimate_step_models(
          dat = dat,
          selection_type = "step",
          steps = .025,
          mean_mods = mean_mods,
          var_mods = var_mods,
          sel_mods = sel_mods,
          sel_zero_mods = sel_zero_mods,
          priors = prior_spec_step,
          vcov_type = vcov_type,
          conf_level = conf_level,
          bootstrap = bootstrap,
          CI_type = CI_type,
          R = R_step,
          retry_bootstrap = retry_bootstrap
        ) %>%
          mutate(model = "3PSM")
        
        res_selection <- bind_rows(
          res_selection, 
          res_3PSM
        )
      }
      
      if ("4PSM" %in% step_models) {
        res_4PSM <- estimate_step_models(
          dat = dat,
          selection_type = "step",
          steps = c(.025,.50),
          mean_mods = mean_mods,
          var_mods = var_mods,
          sel_mods = sel_mods,
          sel_zero_mods = sel_zero_mods,
          priors = prior_spec_step,
          vcov_type = vcov_type,
          conf_level = conf_level,
          bootstrap = bootstrap,
          CI_type = CI_type,
          R = R_step,
          retry_bootstrap = retry_bootstrap
        ) %>%
          mutate(model = "4PSM")
        
        res_selection <- bind_rows(
          res_selection, 
          res_4PSM
        )
      }
      res_comp <- estimate_comparison_methods(
        dat = dat, 
        rho = rho, 
        methods = comparison_methods
      ) %>%
        mutate(model = "Comparison")
      
      bind_rows(res_selection, res_comp)
      
    }, .id = "rep")
  
  if (!summarize_performance) {
    
    return(results)
    
  } else {
    
    summary_res <- 
      results %>%
      merge(true_params) %>%
      calc_performance(winz = winz)
    
    return(summary_res)
    
  }

  
}

