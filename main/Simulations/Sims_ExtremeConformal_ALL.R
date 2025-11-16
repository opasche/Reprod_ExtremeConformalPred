library(tidyverse)
library(here)
library(ggpubr)
library(EnvStats)
library(quantreg)
library(evd)
library(ismev)
library(extRemes)
library(future)
library(doFuture)
library(grf)
library(torch)
library(EQRN)
library(ExtremeCI) # custom profile CI and MLE routines
library(ExtremeConformal)
source("./R/utils/utils.R")
source("./R/simulation_functions/model_functions.R")

## =============================== PARAMETERS ===============================

param_file <- "./main/parameters/sims_params_truth.R"
# param_file <- "./main/parameters/sims_params_EQRN.R"
# param_file <- "./main/parameters/sims_params_Linear.R"
# param_file <- "./main/parameters/sims_params_Uncond.R"


parallel_strat <- "multisession" # "sequential", "multisession", "multicore"
n_workers <- (parallelly::availableCores() - 1) # 12 #(availableCores() - 1) #PARAM

## =============================== END PARAMETERS ===============================

source(param_file)
check_directory(save_path, recursive = TRUE)

start_time <- Sys.time()


add_bias_vect <- function(preds, bias, var_bias) {
  m <- mean(preds)
  p2 <- (preds - m) * var_bias + m + bias
  return(p2)
}

add_bias <- function(preds, bias, var_bias) {
  p2 <- as.matrix(preds)
  for (i in seq(ncol(p2))) {
    p2[, i] <- add_bias_vect(p2[, i, drop = F], bias, var_bias)
  }
  return(p2)
}

## ======== sims ========

grid_l <- purrr::cross(params_list, .filter = NULL)

`%fun%` <- set_doFuture_strategy(parallel_strat, n_workers = n_workers)

results_simulations <- foreach(pars = grid_l, .errorhandling = "stop", .combine = rbind) %fun% {
  source(param_file)

  param_time <- Sys.time()

  model_string <- paste0(pars$model,
    "_", pars$distr,
    paste0("_df", pars$df)[pars$distr != "gaussian"],
    collapse = "_"
  )

  pars_string <- paste0("nc", pars$n_cal,
    "_sb", pars$pred_spread_bias,
    "_ths", pars$threshold_lvls_GPD_max[1], "_", last_elem(pars$threshold_lvls_GPD_max),
    "_u", pars$threshold_lvl_GPD_simple,
    "_", pars$alpha_correction,
    "_", pars$correction_prop,
    "_mo", pars$min_obs_GPD_max,
    "_apn", pars$alpha_profile_naive,
    collapse = "_"
  )

  setup_string <- paste0(model_string, "_", pars_string)

  model_folder <- paste0(save_path, model_string, "/")
  saves_folder <- paste0(model_folder, "saves/")
  check_directory(model_folder, recursive = TRUE)
  check_directory(saves_folder, recursive = TRUE)

  cat("======== Start: ", setup_string, " ========\n")


  if (EQR_method_name == "Uncond" | EQR_method_name == "Linear") {
    # Generate training data
    set.seed(seed_train)
    dat_train <- generate_joint_distribution(n = n_train, p = pars$p, model = pars$model, distr = pars$distr, df = pars$df)
    X_train <- dat_train$X
    y_train <- c(dat_train$Y)
    trueQs_train <- generate_theoretical_quantiles(quantiles = prob_lvls_PI, X = X_train, model = pars$model, distr = pars$distr, df = pars$df)
  }


  # Generate test data
  set.seed(seed_test)
  if (test_data == "grid") {
    n_test <- floor(sqrt(n_test))**2
    warning(paste0("Modified n_test to: ", n_test))
  }
  X_test <- generate_test_data(n_test, pars$p, test_data)


  # GROUND-TRUTH (y_test)
  trueQs_test <- generate_theoretical_quantiles(quantiles = prob_lvls_PI, X = X_test, model = pars$model, distr = pars$distr, df = pars$df)

  av_CQuant <- colMeans(trueQs_test)
  names(av_CQuant) <- prob_lvls_PI


  # ============= EQR PREDICTIONS =============

  if (EQR_method_name == "truth") {
    preds_test <- add_bias(trueQs_test, pars$pred_bias, pars$pred_spread_bias)
  } else if (EQR_method_name == "EQRN") {
    # ============= Load EQRN =============
    source(paste0(EQR_params_folder, model_string, "_bestval.R"))

    if (eqrn_params$hid_f_str == "SSNN") {
      stuct_str <- paste0(
        "sc", paste0(eqrn_params$net_structure$scale, collapse = "_"), "_sh",
        paste0(eqrn_params$net_structure$shape, collapse = "_")
      )
    } else {
      stuct_str <- paste0(eqrn_params$net_structure, "h", collapse = "_")
    }
    params_string <- paste0(
      stuct_str, "_", eqrn_params$hid_f_str, "_", "n"[!eqrn_params$intermediate_q_feature], "u_do", eqrn_params$p_drop * 100,
      "_L2", str_replace(toString(eqrn_params$L2_pen), "([.])", "p"), "_shp",
      str_replace(toString(eqrn_params$shape_penalty), "([.])", "p"), "_", eqrn_params$lr_str
    )

    if (intermediate_method == "grf") {
      fit_grf <- readRDS(paste0(EQR_model_saves_folder, "GRF/GRF_fit_", model_string, ".rds"))
      # Out of bag quantiles prediction on dat$X (for other QR ML methods, would need foldwise construction)
      # intermediate_quantiles <- predict(fit_grf, newdata = NULL, quantiles = c(interm_lvl))$predictions
      # valid_quantiles <- predict(fit_grf, newdata = dat_valid$X, quantiles = c(interm_lvl))$predictions
      # interm_quantiles_all <- rbind(intermediate_quantiles,valid_quantiles)
      # Predict intermediate quantiles on X_test with GRF
      pred_interm <- predict(fit_grf, newdata = X_test, quantiles = c(interm_lvl))$predictions
      
    } else if (intermediate_method == "oracle") {
      # Intermediate quantiles prediction on dat$X and validation set
      # intermediate_quantiles <- generate_theoretical_quantiles(quantiles = c(interm_lvl), X = dat$X, model = model, distr = distr, df = df)
      # valid_quantiles <- generate_theoretical_quantiles(quantiles = c(interm_lvl), X = dat_valid$X, model = model, distr = distr, df = df)
      # interm_quantiles_all <- rbind(intermediate_quantiles,valid_quantiles)
      # Predict intermediate quantiles on X_test
      pred_interm <- generate_theoretical_quantiles(
        quantiles = c(interm_lvl), X = X_test,
        model = pars$model, distr = pars$distr, df = pars$df
      )
    }

    fit_eqrn <- EQRN_load(paste0(EQR_model_saves_folder, "EQRN/", model_string, "/", intermediate_method, "/networks/"), params_string)

    # High quantile prediction
    # pred_grf_test <- predict(fit_grf, newdata = X_test, quantiles = prob_lvls_PI)$predictions
    pred_eqrn <- EQRN_predict(fit_eqrn, X_test, prob_lvls_PI, pred_interm, interm_lvl)
    preds_test <- add_bias(pred_eqrn, pars$pred_bias, pars$pred_spread_bias)
    rm(pred_eqrn)
  } else if (EQR_method_name == "Uncond") {
    pred_uncond <- EQRN::predict_unconditional_quantiles(interm_lvl = EQR_threshold_lvl, quantiles = prob_lvls_PI, Y = y_train, ntest = n_test)
    preds_test <- add_bias(pred_uncond$predictions, pars$pred_bias, pars$pred_spread_bias)
  } else if (EQR_method_name == "Linear") {
    # Fit EQRLin on training data
    EQRLin_rq <- quantreg::rq(Y ~ X1 + X2,
      tau = EQRLin_threshold_lvl,
      data = data.frame(Y = y_train, X1 = X_train[, 1], X2 = X_train[, 2])
    )
    EQRLin_u <- unname(c(predict(EQRLin_rq, newdata = data.frame(X1 = X_train[, 1], X2 = X_train[, 2]))))
    # EQRLin_u <- stats::quantile(y_train, EQRLin_threshold_lvl)
    EQRLin_mle <- ismev::gpd.fit(y_train, EQRLin_u, ydat = X_train, sigl = c(1, 2), maxit = 1e6, show = FALSE)$mle
    EQRLin_sigma_vect <- EQRLin_mle[1:3]
    EQRLin_xi <- EQRLin_mle[4]

    # Predict on X_test
    EQRLin_u <- unname(c(predict(EQRLin_rq, newdata = data.frame(X1 = X_test[, 1], X2 = X_test[, 2]))))
    EQRLin_sigma_tmp <- cbind(rep(1, nrow(X_test)), X_test[, 1:2, drop = F]) %*% EQRLin_sigma_vect
    pred_EQRLin <- matrix(c(as.double(NA)), nrow = nrow(X_test), ncol = length(prob_lvls_PI))
    for (plvl in seq_along(prob_lvls_PI)) {
      pred_EQRLin[, plvl] <- EQRN::GPD_quantiles(
        p = prob_lvls_PI[plvl], p0 = EQRLin_threshold_lvl,
        t_x0 = EQRLin_u, sigma = EQRLin_sigma_tmp, xi = EQRLin_xi
      )
    }
    preds_test <- add_bias(pred_EQRLin, pars$pred_bias, pars$pred_spread_bias)
  } else {
    stop(paste0("EQR method: '", EQR_method_name, "' is not implemented."))
  }


  # ============ CONFORMALIZATION ============

  set.seed(seed_repet)
  sink(paste0(saves_folder, pars_string, ".txt"))
  print(unlist(pars))

  av_trueQ_pred_resid <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  sd_trueQ_pred_resid <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  dQ_Empirical <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  dQ_GPD_profile_naive <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  dQ_GPD_profile <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  dQ_GPD_boot <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  dQ_GPD_delta <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  dQ_GPD_max <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  dQ_GPD_simple <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  covr_Qpred <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  covr_Empirical <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  covr_GPD_profile_naive <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  covr_GPD_profile <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  covr_GPD_delta <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  covr_GPD_boot <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  covr_GPD_max <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  covr_GPD_simple <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  scales_fit <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))
  shapes_fit <- matrix(c(as.double(NA)), nrow = nb_repet, ncol = length(prob_lvls_PI))

  for (i in seq(nb_repet)) {
    # Calibration data
    dat_calibr <- generate_joint_distribution(n = pars$n_cal, p = pars$p, model = pars$model, distr = pars$distr, df = pars$df)
    X_c <- dat_calibr$X
    y_c <- c(dat_calibr$Y)
    trueQs_c <- generate_theoretical_quantiles(quantiles = prob_lvls_PI, X = X_c, model = pars$model, distr = pars$distr, df = pars$df)

    # EQR Predictions on Calibration set

    if (EQR_method_name == "truth") {
      preds_c <- add_bias(trueQs_c, pars$pred_bias, pars$pred_spread_bias)
    } else if (EQR_method_name == "EQRN") {
      if (intermediate_method == "grf") {
        pred_interm_c <- predict(fit_grf, newdata = X_c, quantiles = c(interm_lvl))$predictions
      } else if (intermediate_method == "oracle") {
        pred_interm_c <- generate_theoretical_quantiles(
          quantiles = c(interm_lvl), X = X_c,
          model = pars$model, distr = pars$distr, df = pars$df
        )
      }
      pred_eqrn_c <- EQRN_predict(fit_eqrn, X_c, prob_lvls_PI, pred_interm_c, interm_lvl)
      preds_c <- add_bias(pred_eqrn_c, pars$pred_bias, pars$pred_spread_bias)
      rm(pred_eqrn_c)
    } else if (EQR_method_name == "Uncond") {
      pred_uncond_c <- EQRN::predict_unconditional_quantiles(interm_lvl = EQR_threshold_lvl, quantiles = prob_lvls_PI, Y = y_train, ntest = pars$n_cal)
      preds_c <- add_bias(pred_uncond_c$predictions, pars$pred_bias, pars$pred_spread_bias)
    } else if (EQR_method_name == "Linear") {
      EQRLin_u <- unname(c(predict(EQRLin_rq, newdata = data.frame(X1 = X_c[, 1], X2 = X_c[, 2]))))
      EQRLin_sigma_tmp <- cbind(rep(1, nrow(X_c)), X_c[, 1:2, drop = F]) %*% EQRLin_sigma_vect
      pred_EQRLin_c <- matrix(c(as.double(NA)), nrow = nrow(X_c), ncol = length(prob_lvls_PI))
      for (plvl in seq_along(prob_lvls_PI)) {
        pred_EQRLin_c[, plvl] <- EQRN::GPD_quantiles(
          p = prob_lvls_PI[plvl], p0 = EQRLin_threshold_lvl,
          t_x0 = EQRLin_u, sigma = EQRLin_sigma_tmp, xi = EQRLin_xi
        )
      }
      preds_c <- add_bias(pred_EQRLin_c, pars$pred_bias, pars$pred_spread_bias)
    } else {
      stop(paste0("EQR method: '", EQR_method_name, "' is not implemented."))
    }


    av_trueQ_pred_resid[i, ] <- colMeans((trueQs_c - preds_c))

    for (j in seq_along(prob_lvls_PI)) {
      prob_lvl <- prob_lvls_PI[j]
      print(paste0("-- Repet: ", i, " ---- Prob lvl PI: ", prob_lvl * 100, "% --"))

      sd_trueQ_pred_resid[i, j] <- sd(c(trueQs_c[, j] - preds_c[, j]))

      try({
        cEQR <- conformalize_EQR_unilat(preds_c[, j], y_c,
          coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
          method = "Empirical", threshold_lvls = NULL, min_obs_GPD = 0,
          return_q_list = TRUE
        )
        dQ_Empirical[i, j] <- cEQR$dQ
      })

      try({
        # vrbs <- ifelse((i==3 & prob_lvl==1-10^{-3.5}) | (i==2 & prob_lvl==1-10^{-4}), 'DEBUG', 1)
        vrbs <- 1
        cEQR <- conformalize_EQR_unilat(preds_c[, j], y_c,
          coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
          method = "GPD_profile_naive", threshold_lvls = pars$threshold_lvl_GPD_simple,
          min_obs_GPD = pars$min_obs_GPD_max, alpha_profile_naive = pars$alpha_profile_naive,
          profile_init_step_pos = 100, profile_init_step_neg = 10, profile_tol = 0.001,
          profile_steps_beyond_conf = 5, profile_max_steps = 1e2, return_q_list = TRUE, verbose = vrbs
        )
        dQ_GPD_profile_naive[i, j] <- cEQR$dQ
      })

      try({
        # vrbs <- ifelse((i==3 & prob_lvl==1-10^{-3.5}) | (i==2 & prob_lvl==1-10^{-4}), 'DEBUG', 1)
        vrbs <- 1
        cEQR <- conformalize_EQR_unilat(preds_c[, j], y_c,
          coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
          method = "GPD_profile", threshold_lvls = pars$threshold_lvl_GPD_simple,
          alpha_correction = pars$alpha_correction, correction_prop = pars$correction_prop,
          min_obs_GPD = pars$min_obs_GPD_max, profile_init_step_pos = 100, profile_init_step_neg = 10, profile_tol = 0.001,
          profile_steps_beyond_conf = 5, profile_max_steps = 1e2, return_q_list = TRUE, verbose = vrbs
        )
        dQ_GPD_profile[i, j] <- cEQR$dQ
      })

      try({
        cEQR <- conformalize_EQR_unilat(preds_c[, j], y_c,
          coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
          method = "GPD_boot", threshold_lvls = pars$threshold_lvl_GPD_simple,
          alpha_correction = pars$alpha_correction, correction_prop = pars$correction_prop,
          min_obs_GPD = pars$min_obs_GPD_max, R = 1004, return_q_list = TRUE
        )
        dQ_GPD_boot[i, j] <- cEQR$dQ
      })

      try({
        cEQR <- conformalize_EQR_unilat(preds_c[, j], y_c,
          coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
          method = "GPD_delta", threshold_lvls = pars$threshold_lvl_GPD_simple,
          alpha_correction = pars$alpha_correction, correction_prop = pars$correction_prop,
          min_obs_GPD = pars$min_obs_GPD_max, return_q_list = TRUE
        )
        dQ_GPD_delta[i, j] <- cEQR$dQ
      })

      try({
        cEQR <- conformalize_EQR_unilat(preds_c[, j], y_c,
          coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
          method = "GPD_max", threshold_lvls = pars$threshold_lvls_GPD_max,
          min_obs_GPD = pars$min_obs_GPD_max, return_q_list = TRUE
        )
        dQ_GPD_max[i, j] <- cEQR$dQ
        print(cEQR$dQ_thresholds)
        safe_save_rds(cEQR$dQ_thresholds, paste0(
          saves_folder, "dQ_thresholds/dQ_thresholds_", pars_string,
          "_", prob_lvl, "_", i, ".rds"
        ))
      })

      try({
        cEQR <- conformalize_EQR_unilat(preds_c[, j], y_c,
          coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
          method = "GPD_simple", threshold_lvls = pars$threshold_lvl_GPD_simple,
          min_obs_GPD = pars$min_obs_GPD_max, return_q_list = TRUE
        )
        # OR GRAB ONE cEQR$dQ_thresholds FROM PREVIOUS FIT ?
        dQ_GPD_simple[i, j] <- cEQR$dQ
        if (prob_lvls_PI[j] >= pars$threshold_lvl_GPD_simple) {
          scales_fit[i, j] <- cEQR$sigma
          shapes_fit[i, j] <- cEQR$xi
        }
      })

      covr_Qpred[i, j] <- mean(cond_model_cdf(X_test, (preds_test[, j]),
        model = pars$model, distr = pars$distr, df = pars$df
      ))
      covr_Empirical[i, j] <- mean(cond_model_cdf(X_test, (preds_test[, j] + dQ_Empirical[i, j]),
        model = pars$model, distr = pars$distr, df = pars$df
      ))
      covr_GPD_profile_naive[i, j] <- mean(cond_model_cdf(X_test, (preds_test[, j] + dQ_GPD_profile_naive[i, j]),
        model = pars$model, distr = pars$distr, df = pars$df
      ))
      covr_GPD_profile[i, j] <- mean(cond_model_cdf(X_test, (preds_test[, j] + dQ_GPD_profile[i, j]),
        model = pars$model, distr = pars$distr, df = pars$df
      ))
      covr_GPD_boot[i, j] <- mean(cond_model_cdf(X_test, (preds_test[, j] + dQ_GPD_boot[i, j]),
        model = pars$model, distr = pars$distr, df = pars$df
      ))
      covr_GPD_delta[i, j] <- mean(cond_model_cdf(X_test, (preds_test[, j] + dQ_GPD_delta[i, j]),
        model = pars$model, distr = pars$distr, df = pars$df
      ))
      covr_GPD_max[i, j] <- mean(cond_model_cdf(X_test, (preds_test[, j] + dQ_GPD_max[i, j]),
        model = pars$model, distr = pars$distr, df = pars$df
      ))
      covr_GPD_simple[i, j] <- mean(cond_model_cdf(X_test, (preds_test[, j] + dQ_GPD_simple[i, j]),
        model = pars$model, distr = pars$distr, df = pars$df
      ))
    }
  }

  lvl_names <- roundm(log10(1 - prob_lvls_PI), 2)

  colnames(av_trueQ_pred_resid) <- paste0("1m1e", lvl_names)
  colnames(sd_trueQ_pred_resid) <- paste0("1m1e", lvl_names)
  colnames(dQ_Empirical) <- paste0("1m1e", lvl_names)
  colnames(dQ_GPD_profile_naive) <- paste0("1m1e", lvl_names)
  colnames(dQ_GPD_profile) <- paste0("1m1e", lvl_names)
  colnames(dQ_GPD_boot) <- paste0("1m1e", lvl_names)
  colnames(dQ_GPD_delta) <- paste0("1m1e", lvl_names)
  colnames(dQ_GPD_max) <- paste0("1m1e", lvl_names)
  colnames(dQ_GPD_simple) <- paste0("1m1e", lvl_names)
  colnames(covr_Qpred) <- paste0("1m1e", lvl_names)
  colnames(covr_Empirical) <- paste0("1m1e", lvl_names)
  colnames(covr_GPD_profile_naive) <- paste0("1m1e", lvl_names)
  colnames(covr_GPD_profile) <- paste0("1m1e", lvl_names)
  colnames(covr_GPD_boot) <- paste0("1m1e", lvl_names)
  colnames(covr_GPD_delta) <- paste0("1m1e", lvl_names)
  colnames(covr_GPD_max) <- paste0("1m1e", lvl_names)
  colnames(covr_GPD_simple) <- paste0("1m1e", lvl_names)

  print("dQ_Empirical:")
  print(dQ_Empirical)
  print("dQ_GPD_profile:")
  print(dQ_GPD_profile)
  print("dQ_GPD_profile_naive:")
  print(dQ_GPD_profile_naive)
  print("dQ_GPD_boot:")
  print(dQ_GPD_boot)
  print("dQ_GPD_delta:")
  print(dQ_GPD_delta)
  print("dQ_GPD_max:")
  print(dQ_GPD_max)
  print("dQ_GPD_simple:")
  print(dQ_GPD_simple)
  print("covr_Qpred:")
  print(covr_Qpred)
  print("covr_Empirical:")
  print(covr_Empirical)
  print("covr_GPD_profile:")
  print(covr_GPD_profile)
  print("covr_GPD_profile_naive:")
  print(covr_GPD_profile_naive)
  print("covr_GPD_boot:")
  print(covr_GPD_boot)
  print("covr_GPD_delta:")
  print(covr_GPD_delta)
  print("covr_GPD_max:")
  print(covr_GPD_max)
  print("covr_GPD_simple:")
  print(covr_GPD_simple)

  prop_Inf_prof_a <- colMeans(is.infinite(dQ_GPD_profile_naive))
  prop_Inf_prof_c <- colMeans(is.infinite(dQ_GPD_profile))
  prop_NA_norm <- colMeans(is.na(dQ_GPD_delta))
  prop_NA_boot <- colMeans(is.na(dQ_GPD_boot))

  dQ_GPD_profile_naive[is.infinite(dQ_GPD_profile_naive)] <- NA
  covr_GPD_profile_naive[is.infinite(covr_GPD_profile_naive)] <- NA
  dQ_GPD_profile[is.infinite(dQ_GPD_profile)] <- NA
  covr_GPD_profile[is.infinite(covr_GPD_profile)] <- NA

  average_dQ_Empirical <- colMeans(dQ_Empirical, na.rm = TRUE)
  average_dQ_GPD_profile_naive <- colMeans(dQ_GPD_profile_naive, na.rm = TRUE)
  average_dQ_GPD_profile <- colMeans(dQ_GPD_profile, na.rm = TRUE)
  average_dQ_GPD_boot <- colMeans(dQ_GPD_boot, na.rm = TRUE)
  average_dQ_GPD_delta <- colMeans(dQ_GPD_delta, na.rm = TRUE)
  average_dQ_GPD_max <- colMeans(dQ_GPD_max, na.rm = TRUE)
  average_dQ_GPD_simple <- colMeans(dQ_GPD_simple, na.rm = TRUE)
  average_covr_Qpred <- colMeans(covr_Qpred, na.rm = TRUE)
  average_covr_Empirical <- colMeans(covr_Empirical, na.rm = TRUE)
  average_covr_GPD_profile_naive <- colMeans(covr_GPD_profile_naive, na.rm = TRUE)
  average_covr_GPD_profile <- colMeans(covr_GPD_profile, na.rm = TRUE)
  average_covr_GPD_boot <- colMeans(covr_GPD_boot, na.rm = TRUE)
  average_covr_GPD_delta <- colMeans(covr_GPD_delta, na.rm = TRUE)
  average_covr_GPD_max <- colMeans(covr_GPD_max, na.rm = TRUE)
  average_covr_GPD_simple <- colMeans(covr_GPD_simple, na.rm = TRUE)

  average_av_trueQ_pred_resid <- colMeans(av_trueQ_pred_resid, na.rm = TRUE)
  average_sd_trueQ_pred_resid <- colMeans(sd_trueQ_pred_resid, na.rm = TRUE)
  average_scales_fit <- colMeans(scales_fit, na.rm = TRUE)
  average_shapes_fit <- colMeans(shapes_fit, na.rm = TRUE)

  names(average_dQ_Empirical) <- paste0("av_dQ_emp_", lvl_names)
  names(average_dQ_GPD_profile_naive) <- paste0("av_dQ_GPDpa_", lvl_names)
  names(average_dQ_GPD_profile) <- paste0("av_dQ_GPDpc_", lvl_names)
  names(average_dQ_GPD_boot) <- paste0("av_dQ_GPDboot_", lvl_names)
  names(average_dQ_GPD_delta) <- paste0("av_dQ_GPDnorm_", lvl_names)
  names(average_dQ_GPD_max) <- paste0("av_dQ_GPDm_", lvl_names)
  names(average_dQ_GPD_simple) <- paste0("av_dQ_GPDsingle_", lvl_names)
  names(average_covr_Qpred) <- paste0("Covr_Qpred_", lvl_names)
  names(average_covr_Empirical) <- paste0("Covr_emp_", lvl_names)
  names(average_covr_GPD_profile_naive) <- paste0("Covr_GPDpa_", lvl_names)
  names(average_covr_GPD_profile) <- paste0("Covr_GPDpc_", lvl_names)
  names(average_covr_GPD_boot) <- paste0("Covr_GPDboot_", lvl_names)
  names(average_covr_GPD_delta) <- paste0("Covr_GPDnorm_", lvl_names)
  names(average_covr_GPD_max) <- paste0("Covr_GPDm_", lvl_names)
  names(average_covr_GPD_simple) <- paste0("Covr_GPDsingle_", lvl_names)

  names(average_av_trueQ_pred_resid) <- paste0("av_resid_", lvl_names)
  names(average_sd_trueQ_pred_resid) <- paste0("av_sd_resid_", lvl_names)
  names(average_scales_fit) <- paste0("av_scales_", lvl_names)
  names(average_shapes_fit) <- paste0("av_shapes_", lvl_names)


  print("average_covr_Qpred:")
  print(average_covr_Qpred)
  print("average_dQ_GPD_profile:")
  print(average_dQ_GPD_profile)
  print("average_covr_GPD_profile:")
  print(average_covr_GPD_profile)
  print("average_dQ_GPD_profile_naive:")
  print(average_dQ_GPD_profile_naive)
  print("average_covr_GPD_profile_naive:")
  print(average_covr_GPD_profile_naive)
  print("average_dQ_GPD_boot:")
  print(average_dQ_GPD_boot)
  print("average_covr_GPD_boot:")
  print(average_covr_GPD_boot)
  print("average_dQ_GPD_delta:")
  print(average_dQ_GPD_delta)
  print("average_covr_GPD_delta:")
  print(average_covr_GPD_delta)
  print("average_dQ_GPD_max:")
  print(average_dQ_GPD_max)
  print("average_covr_GPD_max:")
  print(average_covr_GPD_max)
  print("average_dQ_Empirical:")
  print(average_dQ_Empirical)
  print("average_covr_Empirical:")
  print(average_covr_Empirical)
  print("average_dQ_GPD_simple:")
  print(average_dQ_GPD_simple)
  print("average_covr_GPD_simple:")
  print(average_covr_GPD_simple)


  entime_setup <- Sys.time()
  cat("\nRun time setup:\n")
  print(entime_setup - param_time)
  sink()
  cat("\nRun time setup:\n")
  print(entime_setup - param_time)

  output <- c(
    model = pars$model, # unlist(pars),
    distr = pars$distr,
    df = pars$df,
    # pars$pred_bias,
    pred_spread_bias = pars$pred_spread_bias,
    n_cal = pars$n_cal,
    threshold_lvl = pars$threshold_lvl_GPD_simple,
    alpha_correction = pars$alpha_correction,
    correction_prop = pars$correction_prop,
    average_covr_Qpred,
    average_dQ_GPD_profile, average_covr_GPD_profile,
    average_dQ_GPD_profile_naive, average_covr_GPD_profile_naive,
    average_dQ_GPD_boot, average_covr_GPD_boot,
    average_dQ_GPD_delta, average_covr_GPD_delta,
    average_dQ_GPD_max, average_covr_GPD_max,
    average_dQ_Empirical, average_covr_Empirical,
    average_dQ_GPD_simple, average_covr_GPD_simple,
    average_scales_fit, average_shapes_fit,
    average_av_trueQ_pred_resid, average_sd_trueQ_pred_resid,
    threshold_lvls_GPDm = paste0(pars$threshold_lvls_GPD_max[1], "_", last_elem(pars$threshold_lvls_GPD_max)),
    min_obs_GPDm = pars$min_obs_GPD_max,
    alpha_profile_naive = pars$alpha_profile_naive
  )
  RESULTS <- list(
    output = output,
    setup_string = setup_string,
    parameters = par,
    dQ_Empirical = dQ_Empirical,
    dQ_GPD_profile_naive = dQ_GPD_profile_naive,
    dQ_GPD_profile = dQ_GPD_profile,
    dQ_GPD_boot = dQ_GPD_boot,
    dQ_GPD_delta = dQ_GPD_delta,
    dQ_GPD_max = dQ_GPD_max,
    dQ_GPD_simple = dQ_GPD_simple,
    covr_Qpred = covr_Qpred,
    covr_Empirical = covr_Empirical,
    covr_GPD_profile_naive = covr_GPD_profile_naive,
    covr_GPD_profile = covr_GPD_profile,
    covr_GPD_boot = covr_GPD_boot,
    covr_GPD_delta = covr_GPD_delta,
    covr_GPD_max = covr_GPD_max,
    covr_GPD_simple = covr_GPD_simple,
    av_CQuant = av_CQuant,
    prop_Inf_prof_a = prop_Inf_prof_a,
    prop_Inf_prof_c = prop_Inf_prof_c,
    prop_NA_norm = prop_NA_norm,
    prop_NA_boot = prop_NA_boot,
    scales_fit = scales_fit,
    shapes_fit = shapes_fit,
    av_trueQ_pred_resid = av_trueQ_pred_resid,
    sd_trueQ_pred_resid = sd_trueQ_pred_resid
  )
  safe_save_rds(RESULTS, paste0(saves_folder, "Results_", pars_string, ".rds"))
  cat("==== End: ", setup_string, " ====\n\n")
  output
}
results_tibble <- tibble::as_tibble(results_simulations)

filename <- paste0(save_path, "Results_simulations_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")

write_csv(results_tibble, file = filename)

end_doFuture_strategy()

endtime <- Sys.time()
sink(paste0(save_path, "Runtime_simulations_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
cat("\nTotal run time:\n")
print(endtime - start_time)
sink()
cat("\nTotal run time:\n")
print(endtime - start_time)


# Sys.sleep(300)
# system('shutdown -t 30 -s')
