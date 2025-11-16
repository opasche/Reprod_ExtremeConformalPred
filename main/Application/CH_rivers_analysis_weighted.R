library(tidyverse)
library(stringr)
library(lubridate)
library(here)
library(ggpubr)
library(EnvStats)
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
source("R/gbex_wrappers.R")
source("R/EGAM_wrappers.R")
source("R/EXQAR.R")
source("./R/plotting_functions/plot_utils.R")
source("./R/plotting_functions/plot_functions.R")

## =============================== PARAMETERS ===============================

param_file <- "./main/parameters/CH_analysis_p8_p9999_weighted.R"

source(param_file)

# n_years_cal <- 10 # 3 5 7 12

## =============================== END PARAMETERS ===============================

cat("\n======== DATA WRANGLING ========\n")

qrn_params_string <- paste0(
  "qrrnn_", par_qrn$rnn_type, "_", par_qrn$num_layers, "x", par_qrn$hidden_size, "_s", par_qrn$seq_len, "_do", par_qrn$p_drop * 100,
  "_L2", str_replace(toString(par_qrn$L2_pen), "([.])", "p"), "_lr", str_replace(toString(par_qrn$learning_rate), "([.])", "p")
)

params_string <- paste0(
  "reqrnn_", par_eqrn$rnn_type, "_", par_eqrn$num_layers, "x", par_eqrn$hidden_size, "_",
  "n"[!par_eqrn$intermediate_q_feature], "u_s", par_eqrn$seq_len, "_do", par_eqrn$p_drop * 100,
  "_L2", str_replace(toString(par_eqrn$L2_pen), "([.])", "p"), "_lr", str_replace(toString(par_eqrn$learning_rate), "([.])", "p")
)

prob_lvls_name_str <- str_replace_all(paste0(prob_lvls_names, collapse = "_"), "[.]", "p")

set.seed(seedR)
check_directory(save_path, recursive = TRUE)
dQ_plots_path <- paste0(save_path, "dQ_plots_nyc", n_years_cal, "_lvls_", prob_lvls_name_str, "/")
dQ_calibr_path <- paste0(dQ_plots_path, "dQ_calibration/")
check_directory(paste0(dQ_calibr_path, "secondary_plots/"), recursive = TRUE)
check_directory(paste0(save_path, "checkpoints/"), recursive = TRUE)
# if(do_all_EQR_methods){check_directory(paste0(dQ_plots_path,"otherEQR/"), recursive=TRUE)}

# For English month names in plots:
Sys.setlocale("LC_TIME", "English_UK")

start_time <- Sys.time()

nb_lvls <- length(prob_lvls_PI)

# Data
if (!file.exists(paste0(interm_path, "Data_backup.rds"))) {
  stop("Data file not found")
} else {
  data_save <- readRDS(paste0(interm_path, "Data_backup.rds"))
  X <- data_save$X # nobs: 31046 = n_train_all + n_test
  Y <- data_save$Y
  Dates <- data_save$Dates
  n_train <- data_save$n_train # 7762
  n_valid <- data_save$n_valid # 2587
  n_test <- data_save$n_test # 20697
  seq_len <- data_save$seq_len # 10
  n_train_all <- n_train + n_valid # 10349
  n_tot <- n_train_all + n_test # 31046
}
rm(data_save)
# Dates[c(1,n_train,n_trcal,n_tot)]
if (!is.null(n_years_cal)) {
  cal_endtime <- as.Date(paste0(1951 + n_years_cal, "-04-02"))
  ind_endcal <- which(Dates == cal_endtime)
  if (length(ind_endcal) == 0) {
    stop("cal_endtime not found.")
  }
  n_cal <- ind_endcal - n_train
  n_trcal <- n_train + n_cal
} else {
  n_cal <- n_valid
  n_trcal <- n_train_all
}

if (!is.null(test_endtime)) {
  ind_endtime <- which(Dates == test_endtime)
  if (length(ind_endtime) == 0) {
    stop("test_endtime not found.")
  }
} else {
  ind_endtime <- n_tot
}
n_test <- ind_endtime - n_trcal # sum(Dates[(n_trcal+1):n_tot] <= test_endtime)
n_tot <- n_trcal + n_test
# X <- X[1:n_tot, , drop=F]
# Y <- Y[1:n_tot]
# Dates <- Dates[1:n_tot]

if (par_qrn$seq_len != seq_len) {
  stop("different seq_len.")
}

X_train <- X[1:n_train, , drop = F] # nobs: 7762 = n_train
y_train <- Y[1:n_train] # nobs: 7762 = n_train
# X_valid <- X[(n_train+1-seq_len):(n_train+n_valid), , drop=F] # nobs: 2597 = seq_len + n_valid
# y_valid <- Y[(n_train+1-seq_len):(n_train+n_valid)] # nobs: 2597 = seq_len + n_valid
X_cal <- X[(n_train + 1 - seq_len):(n_train + n_cal), , drop = F] # nobs: 2597 = seq_len + n_cal
y_cal <- Y[(n_train + 1 - seq_len):(n_train + n_cal)] # nobs: 2597 = seq_len + n_cal
X_test <- X[(n_train + n_cal + 1 - seq_len):(n_train + n_cal + n_test), , drop = F] # nobs: 20707 = seq_len + n_test
y_test <- Y[(n_train + n_cal + 1 - seq_len):(n_train + n_cal + n_test)] # nobs: 20707 = seq_len + n_test

X_trcal <- X[1:(n_train + n_cal), , drop = F] # nobs: 10349 = n_trcal = n_train + n_cal
y_trcal <- Y[1:(n_train + n_cal)] # nobs: 10349 = n_trcal = n_train + n_cal


cat("\n======== MODEL PREDICTIONS ========\n")

## ======= INTERMEDIATE QUANTILES =======

if (intermediate_method == "qrn") {
  # QRNN fit
  foldwise_obj <- readRDS(paste0(interm_path, "Results_", qrn_params_string, ".rds"))
  foldwise_obj$fits <- list()
  for (k in 1:(foldwise_obj$n_folds)) {
    foldwise_obj$fits[[k]] <- EQRN_load(paste0(interm_path, "networks/"), paste0(qrn_params_string, "_f", k))
  }
  # Intermediate quantiles on all data
  interm_quantiles_all <- matrix(foldwise_obj$predictions, ncol = 1)
  thresh_quant_all <- rbind(interm_quantiles_all, foldwise_obj$test_predictions[, (foldwise_obj$n_folds + 1), drop = F])
  rm(foldwise_obj)
} else if (intermediate_method == "oracle") {
  stop("No ground truth for real data.")
}
intermediate_quantiles <- thresh_quant_all[1:n_train, , drop = F] # nobs: 7762 = n_train
# interm_quant_val <- thresh_quant_all[(n_train+1-par_qrn$seq_len):(n_train+n_valid), , drop=F] # nobs: 2597 = seq_len + n_cal
interm_quant_cal <- thresh_quant_all[(n_train + 1 - par_qrn$seq_len):(n_train + n_cal), , drop = F] # nobs: 2597 = seq_len + n_cal
interm_quantiles_all <- thresh_quant_all[1:(n_train + n_cal), , drop = F] # nobs: 10349 = n_trcal = n_train + n_cal
# Intermediate quantile predictions on X_test
pred_interm <- thresh_quant_all[(n_train + n_cal + 1 - par_qrn$seq_len):(n_train + n_cal + n_test), , drop = F] # nobs: 20707 = seq_len + n_test


## ======== EQRN FIT ========

# Fit EQRN with intermediate (or oracle) quantiles
if ((!dir.exists(paste0(path_eqrn, "networks/", params_string, "/"))) | force_refit) {
  stop("Pretrained EQRN model not found.")
  # torch_manual_seed(seedT)
  # fit_eqrn <- EQRN_fit_restart(X_train, y_train, intermediate_quantiles=intermediate_quantiles, interm_lvl=interm_lvl, number_fits=par_eqrn$nb_fits,
  #                               shape_fixed=par_eqrn$shape_fixed, hidden_size=par_eqrn$hidden_size, num_layers=par_eqrn$num_layers,
  #                               rnn_type=par_eqrn$rnn_type, p_drop=par_eqrn$p_drop, intermediate_q_feature=par_eqrn$intermediate_q_feature,
  #                               learning_rate=par_eqrn$learning_rate, L2_pen=par_eqrn$L2_pen, seq_len=par_eqrn$seq_len,
  #                               shape_penalty=par_eqrn$shape_penalty, scale_features=par_eqrn$scale_features, n_epochs=par_eqrn$n_epochs,
  #                               batch_size=par_eqrn$batch_size, X_valid=X_valid, y_valid=y_valid, quant_valid=interm_quant_val,
  #                               lr_decay=par_eqrn$lr_decay, patience_decay=par_eqrn$patience_decay, min_lr=par_eqrn$min_lr,
  #                               patience_stop=par_eqrn$patience_stop, tol=par_eqrn$tol, orthogonal_gpd=par_eqrn$orthogonal_gpd,
  #                               patience_lag=par_eqrn$patience_lag, data_type="seq")
  # EQRN_save(fit_eqrn, paste0(path_eqrn, "networks/"), params_string)
} else {
  device <- EQRN::default_device() # Legacy device variable for old save format
  fit_eqrn <- EQRN_load(paste0(path_eqrn, "networks/"), params_string)
  # if(file.exists(paste0(path_eqrn, "Results_",params_string,".rds"))){
  RESULTS_gs <- readRDS(paste0(path_eqrn, "Results_", params_string, ".rds"))
  if (any(unlist(par_eqrn) != RESULTS_gs$output[1:length(par_eqrn)])) {
    stop("Different parameters between saved and desired EQRN model.")
  }
  # }
}


cat("\nElapsed time (EQRN fit):\n")
print(Sys.time() - start_time)


## ======== TESTING (at levels prob_lvls_PI) ========

# Final EQRN quantile predictions on X_test (and X_cal)
pred_eqrn_cal <- EQRN_predict_seq(fit_eqrn, X_cal, y_cal, prob_lvls_PI, interm_quant_cal, interm_lvl, crop_predictions = TRUE) # nobs: 2587 = n_cal
pred_eqrn <- EQRN_predict_seq(fit_eqrn, X_test, y_test, prob_lvls_PI, pred_interm, interm_lvl, crop_predictions = TRUE) # [params$seq_len+(1:n_test)]  # nobs: 20697 = n_test
pred_eqrn_params <- EQRN_predict_params_seq(fit_eqrn, X_test, y_test,
  intermediate_quantiles = pred_interm,
  return_parametrization = "classical"
)

# UNCONDITIONAL predicted quantile(s) (Y quantile on X_train)
pred_unc_cal <- predict_unconditional_quantiles(interm_lvl = interm_lvl, quantiles = prob_lvls_PI, Y = y_train, ntest = n_cal)
pred_unc <- predict_unconditional_quantiles(interm_lvl = interm_lvl, quantiles = prob_lvls_PI, Y = y_train, ntest = n_test)
pred_unc_fromall <- predict_unconditional_quantiles(interm_lvl = interm_lvl, quantiles = prob_lvls_PI, Y = y_trcal, ntest = n_test)

# SEMI-CONDITIONAL predicted quantiles
pred_semicond_cal <- predict_GPD_semiconditional(
  Y = y_trcal[(seq_len + 1):n_train], interm_lvl = interm_lvl, thresh_quantiles = intermediate_quantiles[(seq_len + 1):n_train],
  interm_quantiles_test = interm_quantiles_all[n_train + (1:n_cal)], prob_lvls_predict = prob_lvls_PI
) # nobs: 2587 = n_cal
pred_semicond <- predict_GPD_semiconditional(
  Y = y_trcal[(seq_len + 1):n_train], interm_lvl = interm_lvl, thresh_quantiles = intermediate_quantiles[(seq_len + 1):n_train],
  interm_quantiles_test = pred_interm[seq_len + (1:n_test)], prob_lvls_predict = prob_lvls_PI
) # nobs: 20697 = n_test
pred_semicond_fromall <- predict_GPD_semiconditional(
  Y = y_trcal[(seq_len + 1):n_trcal], interm_lvl = interm_lvl, thresh_quantiles = interm_quantiles_all[(seq_len + 1):n_trcal],
  interm_quantiles_test = pred_interm[seq_len + (1:n_test)], prob_lvls_predict = prob_lvls_PI
) # nobs: 20697 = n_test


cat("\nElapsed time (EQRN and semi/un-cond predictions):\n")
print(Sys.time() - start_time)

## ======== Block maxima PoT and empirical fits for 100y event ========

PoT_trcal_sEQR <- c(predict_unconditional_quantiles(interm_lvl = interm_lvl, quantiles = prob_lvls_PI, Y = y_trcal, ntest = 1)$predictions)
PoT_trcal_sECC <- c(predict_unconditional_quantiles(interm_lvl = threshold_lvl_GPD_simple, quantiles = prob_lvls_PI, Y = y_trcal, ntest = 1)$predictions)

# Select observations and date index for block maxima (and PoT, empirical) approaches
Y_rl <- y_trcal
Dates_rl <- Dates[1:n_trcal]

years_return100 <- c(100)
p_daily_yr100 <- (1 - 1 / (years_return100 * 365.25)) # corresponding to 100y event

Ymax_table <- tibble(Year = lubridate::year(Dates_rl), Y = Y_rl) %>%
  group_by(Year) %>%
  summarise(ymax = max(Y))
Ymax <- Ymax_table$ymax[1:length(Ymax_table$ymax) - 1]
gev_fit <- ismev::gev.fit(Ymax, method = "Nelder-Mead", maxit = 1e6, show = FALSE)
return_lvl_100y <- evd::qgev(1 - 1 / years_return100, loc = gev_fit$mle[1], scale = gev_fit$mle[2], shape = gev_fit$mle[3])
PoT_100yrl <- c(predict_unconditional_quantiles(interm_lvl = interm_lvl, quantiles = p_daily_yr100, Y = Y_rl, ntest = 1)$predictions)
empquant_100yrl <- quantile(Y_rl, p_daily_yr100)


rm(list = c("fit_eqrn"))

## ======== Other EQR FITS =========
if (do_all_EQR_methods) {
  if (file.exists(paste0(save_path, "checkpoints/", "otherEQR_preds_nyc", n_years_cal, "_lvls_", prob_lvls_name_str, ".rds"))) {
    cat("Loading existing EQR predictions!\n")
    otherEQR_preds <- readRDS(paste0(save_path, "checkpoints/", "otherEQR_preds_nyc", n_years_cal, "_lvls_", prob_lvls_name_str, ".rds"))
    for (nm in names(otherEQR_preds)) {
      assign(nm, otherEQR_preds[[nm]])
    }
    rm(otherEQR_preds)
  } else {
    lagged_trcal <- lagged_features(X = cbind(y_trcal, X_trcal), max_lag = grf_pars$timedep, drop_present = TRUE)
    lagged_train <- lagged_features(X = cbind(y_train, X_train), max_lag = grf_pars$timedep, drop_present = TRUE)
    lagged_cal <- lagged_features(X = cbind(y_cal, X_cal), max_lag = grf_pars$timedep, drop_present = TRUE)
    lagged_test <- lagged_features(X = cbind(y_test, X_test), max_lag = grf_pars$timedep, drop_present = TRUE)

    fit_grf <- quantile_forest(lagged_train, y_train[(grf_pars$timedep + 1):length(y_train)],
      num.trees = grf_pars$num.trees, quantiles = grf_pars$quantiles_fit, sample.fraction = grf_pars$sample.fraction, # mtry=grf_pars$mtry,
      min.node.size = grf_pars$min.node.size, honesty = grf_pars$honesty,
      honesty.fraction = grf_pars$honesty.fraction, honesty.prune.leaves = grf_pars$honesty.prune.leaves,
      alpha = grf_pars$alpha, imbalance.penalty = grf_pars$imbalance.penalty, seed = seedGRF
    ) # ,compute.oob.predictions = FALSE

    if (interm_method_otherEQR == "qrn") {
      # QRNN fit
      foldwise_obj <- readRDS(paste0(interm_path, "Results_", qrn_params_string, ".rds"))
      foldwise_obj$fits <- list()
      for (k in 1:(foldwise_obj$n_folds)) {
        foldwise_obj$fits[[k]] <- EQRN_load(paste0(interm_path, "networks/"), paste0(qrn_params_string, "_f", k))
      }
      # Intermediate quantiles on all data
      thresh_quant_all_c <- rbind(
        matrix(foldwise_obj$predictions, ncol = 1),
        foldwise_obj$test_predictions[, (foldwise_obj$n_folds + 1), drop = F]
      )
      rm(foldwise_obj)
    } else if (interm_method_otherEQR == "grf") {
      # Intermediate quantiles all data
      pred_grf_interm_trcal <- predict(fit_grf, newdata = NULL, quantiles = c(interm_lvl))$predictions
      pred_grf_interm_test <- predict(fit_grf, newdata = lagged_test, quantiles = c(interm_lvl))$predictions
      thresh_quant_all_c <- rbind(matrix(as.double(NA), nrow = grf_pars$timedep, ncol = 1), pred_grf_interm_trcal, pred_grf_interm_test)
    } else if (interm_method_otherEQR == "oracle") {
      stop("No ground truth for real data.")
    }
    interm_quantiles_tr_c <- thresh_quant_all_c[1:n_train, , drop = F]
    interm_quantiles_cal_c <- thresh_quant_all_c[(n_train + 1 - par_qrn$seq_len):(n_train + n_cal), , drop = F]
    interm_quantiles_trall_c <- thresh_quant_all_c[1:(n_train + n_cal), , drop = F]
    pred_interm_c <- thresh_quant_all_c[(n_train + n_cal + 1 - par_qrn$seq_len):(n_train + n_cal + n_test), , drop = F]

    lagged_interm_q_tr <- interm_quantiles_tr_c[(grf_pars$timedep + 1):length(interm_quantiles_tr_c), , drop = F]
    lagged_interm_q_cal <- interm_quantiles_cal_c[(grf_pars$timedep + 1):length(interm_quantiles_cal_c), , drop = F]
    lagged_interm_q_trall <- interm_quantiles_trall_c[(grf_pars$timedep + 1):length(interm_quantiles_trall_c), , drop = F]
    lagged_interm_q_test <- pred_interm_c[(grf_pars$timedep + 1):length(pred_interm_c), , drop = F]
    # High quantile prediction with GRF
    pred_grf_test <- predict(fit_grf, newdata = lagged_test, quantiles = prob_lvls_PI)$predictions
    pred_grf_cal <- predict(fit_grf, newdata = lagged_cal, quantiles = prob_lvls_PI)$predictions

    if (file.exists("./saves/GBEX/Switzerland/gbex_train.rds")) {
      fit_gbex <- readRDS("./saves/GBEX/Switzerland/gbex_train.rds")
    } else {
      fit_gbex <- gbex_fit(
        X = lagged_train, y = y_train[(grf_pars$timedep + 1):length(y_train)], intermediate_quantiles = lagged_interm_q_tr,
        interm_lvl = interm_lvl, intermediate_q_feature = gbex_params$intermediate_q_feature, scale_features = gbex_params$scale_features,
        B = gbex_params$B, lambda = gbex_params$lambda, lambda_ratio = gbex_params$lambda_ratio,
        lambda_scale = gbex_params$lambda_scale, depth = gbex_params$depth, sf = gbex_params$sf
      )
      # safe_save_rds(fit_gbex, "./saves/GBEX/Switzerland/gbex_train.rds")
    }
    if (file.exists("./saves/EGAM/Switzerland/egam_train.rds")) {
      fit_egam <- readRDS("./saves/EGAM/Switzerland/egam_train.rds")
    } else {
      fit_egam <- fit_gpd_gam(
        X = lagged_train, y = y_train[(grf_pars$timedep + 1):length(y_train)],
        intermediate_quantiles = lagged_interm_q_tr, interm_lvl = interm_lvl, model_shape = egam_params$model_shape,
        intermediate_q_feature = egam_params$intermediate_q_feature, scale_features = egam_params$scale_features
      )
      safe_save_rds(fit_egam, "./saves/EGAM/Switzerland/egam_train.rds")
    }
    if (file.exists("./saves/EXQAR/Switzerland/exqar_train.rds")) {
      fit_exqar <- readRDS("./saves/EXQAR/Switzerland/exqar_train.rds")
    } else {
      fit_exqar <- EXQAR_fit(y_train,
        X = X_train, lag = grf_pars$timedep,
        delta1 = exqar_params$delta1, delta2 = exqar_params$delta2
      )
      safe_save_rds(fit_exqar, "./saves/EXQAR/Switzerland/exqar_train.rds")
    }

    pred_gbex <- gbex_predict(fit_gbex, lagged_test, to_predict = prob_lvls_PI, intermediate_quantiles = lagged_interm_q_test, interm_lvl = interm_lvl)
    pred_egam <- predict_gpd_gam(fit_egam, lagged_test,
      to_predict = prob_lvls_PI,
      intermediate_quantiles = lagged_interm_q_test, interm_lvl = interm_lvl
    )
    pred_exqar <- EXQAR_predict(fit_exqar, y_test, X = X_test, prob_lvls_PI, tol = 1e-4, min_prop = 0.3, return_infos = FALSE)

    pred_gbex_cal <- gbex_predict(fit_gbex, lagged_cal, to_predict = prob_lvls_PI, intermediate_quantiles = lagged_interm_q_cal, interm_lvl = interm_lvl)
    pred_egam_cal <- predict_gpd_gam(fit_egam, lagged_cal,
      to_predict = prob_lvls_PI,
      intermediate_quantiles = lagged_interm_q_cal, interm_lvl = interm_lvl
    )
    pred_exqar_cal <- EXQAR_predict(fit_exqar, y_cal, X = X_cal, prob_lvls_PI, tol = 1e-4, min_prop = 0.3, return_infos = FALSE)

    otherEQR_preds <- list(
      pred_gbex = pred_gbex, pred_gbex_cal = pred_gbex_cal,
      pred_egam = pred_egam, pred_egam_cal = pred_egam_cal,
      pred_exqar = pred_exqar, pred_exqar_cal = pred_exqar_cal,
      pred_grf_test = pred_grf_test, pred_grf_cal = pred_grf_cal
    )
    
    safe_save_rds(otherEQR_preds, paste0(save_path, "checkpoints/", "otherEQR_preds_nyc", n_years_cal, "_lvls_", prob_lvls_name_str, ".rds"))
    rm(list = c(
      "fit_exqar", "fit_egam", "fit_gbex", "fit_grf", "otherEQR_preds",
      "lagged_trcal", "lagged_train", "lagged_cal", "lagged_test",
      "interm_quantiles_tr_c", "interm_quantiles_cal_c", "interm_quantiles_trall_c", "pred_interm_c",
      "lagged_interm_q_tr", "lagged_interm_q_cal", "lagged_interm_q_trall", "lagged_interm_q_test"
    ))
  }
  cat("\nElapsed time (GBEX, EXQAR, EGAM fits):\n")
  print(Sys.time() - start_time)
}

rm(list = c(
  "interm_quantiles_all", "interm_quant_cal", "pred_interm", "thresh_quant_all", "intermediate_quantiles",
  "X", "Y", "X_train", "y_train", "X_trcal", "y_trcal", "X_cal", "X_test"
))

## ============= CONFORMALIZATION ==============

cat("\n======== CONFORMALIZATION ========\n")

# Yearly seasonal weights for conformalization

seasonal_blocks <- function(dates, nb_yearly_blocks = 24) {
  # months <- lubridate::month(dates)
  # lubridate::days_in_month(dates)
  y_days <- lubridate::yday(dates)
  leap_year <- lubridate::leap_year(dates)
  block_ids <- rep(as.integer(NA), length(dates))

  yblock_seq <- EQRN::roundm(seq(1, 365 + 1, length.out = nb_yearly_blocks + 1))
  yblock_seq_leap <- EQRN::roundm(seq(1, 366 + 1, length.out = nb_yearly_blocks + 1))


  for (i in seq(nb_yearly_blocks)) {
    block_ids[!leap_year & y_days >= yblock_seq[i] & y_days <= (yblock_seq[i + 1] - 1)] <- i
    block_ids[leap_year & y_days >= yblock_seq_leap[i] & y_days <= (yblock_seq_leap[i + 1] - 1)] <- i
  }
  return(as.integer(block_ids))
}

seasonal_block_weights <- function(max_block_id, nb_yearly_blocks = 24) {
  seasonal_weights <- cos(
    seq(0, 2 * pi, length.out = nb_yearly_blocks + 1)[-1] - max_block_id / nb_yearly_blocks * 2 * pi
  ) + 1
  return(seasonal_weights)
}

seasonal_weights_yearly_blocks <- function(dates, max_block_id, nb_yearly_blocks = 24) {
  block_ids <- seasonal_blocks(dates = dates, nb_yearly_blocks = nb_yearly_blocks)
  seasonal_weights <- seasonal_block_weights(max_block_id = max_block_id, nb_yearly_blocks = nb_yearly_blocks)
  weights_vec <- seasonal_weights[block_ids]
  return(weights_vec)
}


y_c <- y_cal[seq_len + (1:n_cal)]
Dates_c <- Dates[n_train + (1:n_cal)]
Dates_test <- Dates[n_trcal + (1:n_test)]
# block_ids_c_b <- seasonal_blocks(Dates_c, nb_yearly_blocks=nb_yearly_blocks)
block_ids_test <- seasonal_blocks(Dates_test, nb_yearly_blocks = nb_yearly_blocks)

if (!file.exists(paste0(save_path, "checkpoints/", "pred_model_list_final_nyc", n_years_cal, "_lvls_", prob_lvls_name_str, ".rds"))) {
  # Initialise results storage
  pred_model_list <- list(
    EQRN = list(name = "reqrn", preds_c = pred_eqrn_cal, preds_test = pred_eqrn, f = "", c = "EQRN", namef = params_string), # c=REQRN
    semicond = list(name = "semicond", preds_c = pred_semicond_cal$predictions, preds_test = pred_semicond$predictions, f = "", c = "Semicond"),
    uncond = list(name = "uncond", preds_c = pred_unc_cal$predictions, preds_test = pred_unc$predictions, f = "", c = "Uncond")
  )

  if (do_all_EQR_methods) {
    pred_model_list <- c(
      pred_model_list,
      list(
        GBEX = list(name = "gbex", preds_c = pred_gbex_cal, preds_test = pred_gbex, f = "", c = "GBEX"),
        EGAM = list(name = "egam", preds_c = pred_egam_cal, preds_test = pred_egam, f = "", c = "EGAM"),
        EQAR = list(name = "exqar", preds_c = pred_exqar_cal, preds_test = pred_exqar, f = "", c = "EXQAR")
      )
    )
  }
  
  for (i in seq_along(pred_model_list)) {
    for (dQ_met_nm in names_dQ_methods) {
      pred_model_list[[i]][[dQ_met_nm]] <- matrix(as.double(NA), nrow = nb_yearly_blocks, ncol = nb_lvls)
      pred_model_list[[i]][[paste0("Cpred_", substring(dQ_met_nm, 4))]] <- pred_model_list[[i]]$preds_test
    }
    pred_model_list[[i]]$scales_fit <- matrix(as.double(NA), nrow = nb_yearly_blocks, ncol = nb_lvls)
    pred_model_list[[i]]$shapes_fit <- matrix(as.double(NA), nrow = nb_yearly_blocks, ncol = nb_lvls)
  }

  sink(paste0(dQ_plots_path, "Conformal_EV_Stats", ".txt"), append = FALSE)
  cat(paste0("==== ", params_string, ": ===="), "\n")
  cat(paste0("Av. predicted shape param.: ", mean(pred_eqrn_params$shapes), " sd: ", sd(pred_eqrn_params$shapes)), "\n")
  cat(paste0("Av. predicted scale param.: ", mean(pred_eqrn_params$scales), " sd: ", sd(pred_eqrn_params$scales)), "\n")
  cat("\n")
  cat(paste0("==== ", "semicond", ": ===="), "\n")
  cat(paste0("Predicted shape param.: ", pred_semicond_cal$pars[["shape"]]), "\n")
  cat(paste0("Predicted scale param.: ", pred_semicond_cal$pars[["scale"]]), "\n")
  cat("\n")
  cat(paste0("==== ", "uncond", ": ===="), "\n")
  cat(paste0("Predicted shape param.: ", mean(pred_unc_cal$pars[, 2])), "\n")
  cat(paste0("Predicted scale param.: ", mean(pred_unc_cal$pars[, 1])), "\n")
  cat("\n\n")
  sink()

  sink(paste0(dQ_plots_path, "dQ_results_models", ".txt"), append = FALSE)
  cat("")
  sink()


  # START CONFORMALIZATION (seasonally weighted by blocks)


  for (i in seq_along(pred_model_list)) {
    for (j in seq_along(prob_lvls_PI)) {
      cat("Start: ", pred_model_list[[i]]$name, " | ", prob_lvls_names[j], "\n", sep = "")

      preds_c <- c(pred_model_list[[i]]$preds_c[, j])

      for (b in seq(nb_yearly_blocks)) {
        weights_c_b <- seasonal_weights_yearly_blocks(Dates_c, max_block_id = b, nb_yearly_blocks = nb_yearly_blocks)

        set.seed(seedConfstart)

        verbl <- 1 # 1 # if(prob_lvls_PI[j]==0.999){10}else{2} # j=6

        try({
          cEQR <- conformalize_EQR_unilat(preds_c, y_c,
            coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
            method = "Empirical", threshold_lvls = NULL, min_obs_GPD = 0,
            obs_weights = weights_c_b, test_weight = max(weights_c_b), return_q_list = TRUE, verbose = verbl
          )
          pred_model_list[[i]]$dQ_Empirical[b, j] <- cEQR$dQ
        })

        try({
          cEQR <- conformalize_EQR_unilat(preds_c, y_c,
            coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
            method = "GPD_profile", threshold_lvls = threshold_lvl_GPD_simple,
            alpha_correction = alpha_correction, correction_prop = correction_prop,
            min_obs_GPD = min_obs_GPD_max, obs_weights = weights_c_b, return_q_list = TRUE, verbose = verbl
          )
          pred_model_list[[i]]$dQ_GPD_profile[b, j] <- cEQR$dQ
        })

        try({
          cEQR <- conformalize_EQR_unilat(preds_c, y_c,
            coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
            method = "GPD_boot", threshold_lvls = threshold_lvl_GPD_simple,
            alpha_correction = alpha_correction, correction_prop = correction_prop,
            min_obs_GPD = min_obs_GPD_max, R = 1004, obs_weights = weights_c_b, return_q_list = TRUE, verbose = verbl
          )
          pred_model_list[[i]]$dQ_GPD_boot[b, j] <- cEQR$dQ
        })

        try({
          cEQR <- conformalize_EQR_unilat(preds_c, y_c,
            coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
            method = "GPD_delta", threshold_lvls = threshold_lvl_GPD_simple,
            alpha_correction = alpha_correction, correction_prop = correction_prop,
            min_obs_GPD = min_obs_GPD_max, obs_weights = weights_c_b, return_q_list = TRUE, verbose = verbl
          )
          pred_model_list[[i]]$dQ_GPD_delta[b, j] <- cEQR$dQ
        })

        if (do_all_dQ_methods) {
          try({
            cEQR <- conformalize_EQR_unilat(preds_c, y_c,
              coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
              method = "GPD_profile_naive", threshold_lvls = threshold_lvl_GPD_simple,
              min_obs_GPD = min_obs_GPD_max, alpha_profile_naive = alpha_profile_naive,
              obs_weights = weights_c_b, return_q_list = TRUE, verbose = verbl
            )
            pred_model_list[[i]]$dQ_GPD_profile_naive[b, j] <- cEQR$dQ
          })

          try({
            cEQR <- conformalize_EQR_unilat(preds_c, y_c,
              coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
              method = "GPD_max", threshold_lvls = threshold_lvls_GPD_max,
              min_obs_GPD = min_obs_GPD_max, obs_weights = weights_c_b, return_q_list = TRUE, verbose = verbl
            )
            pred_model_list[[i]]$dQ_GPD_max[b, j] <- cEQR$dQ
          })
        }

        try({
          cEQR <- conformalize_EQR_unilat(preds_c, y_c,
            coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j],
            method = "GPD_simple", threshold_lvls = threshold_lvl_GPD_simple,
            min_obs_GPD = min_obs_GPD_max, obs_weights = weights_c_b, return_q_list = TRUE, verbose = verbl
          )
          # OR GRAB ONE cEQR$dQ_thresholds FROM PREVIOUS FIT?
          pred_model_list[[i]]$dQ_GPD_simple[b, j] <- cEQR$dQ
          if (prob_lvls_PI[j] >= threshold_lvl_GPD_simple) {
            pred_model_list[[i]]$scales_fit[b, j] <- cEQR$sigma
            pred_model_list[[i]]$shapes_fit[b, j] <- cEQR$xi
          }
        })

        # Safe profile-likelihood method
        if (pred_model_list[[i]]$dQ_GPD_profile[b, j] < Inf) {
          pred_model_list[[i]]$dQ_GPD_safeprofile[b, j] <- pred_model_list[[i]]$dQ_GPD_profile[b, j]
        } else if (!is.na(pred_model_list[[i]]$dQ_GPD_boot[b, j])) {
          pred_model_list[[i]]$dQ_GPD_safeprofile[b, j] <- pred_model_list[[i]]$dQ_GPD_boot[b, j]
        } else if (!is.na(pred_model_list[[i]]$dQ_GPD_delta[b, j])) {
          pred_model_list[[i]]$dQ_GPD_safeprofile[b, j] <- pred_model_list[[i]]$dQ_GPD_delta[b, j]
        } else {
          pred_model_list[[i]]$dQ_GPD_safeprofile[b, j] <- Inf
        }
      }

      # Final conformal PI endpoints on the test set
      for (dQ_met_nm in names_dQ_methods) {
        pred_model_list[[i]][[paste0("Cpred_", substring(dQ_met_nm, 4))]][, j] <- block_weighted_conformal_PI_unilat(
          Q_pred = c(pred_model_list[[i]]$preds_test[, j]),
          block_ids = block_ids_test,
          dQ_blocks = c(pred_model_list[[i]][[dQ_met_nm]][, j]),
          return_format = "upper_limit", coverage_proba = prob_lvls_PI[j], coverage_alpha = 1 - prob_lvls_PI[j]
        )
      }
    }

    sink(paste0(dQ_plots_path, "Conformal_EV_Stats", ".txt"), append = TRUE)
    cat(paste0("==== ", pred_model_list[[i]]$name, ": ===="), "\n")
    cat(paste0("Quantile levels: ", paste0(prob_lvls_names, collapse = " | ")), "\n")
    cat(paste0("Residual shape param.: ", "\n")) 
    print(pred_model_list[[i]]$shapes_fit)
    cat(paste0("Residual scale param.: ", "\n")) 
    print(pred_model_list[[i]]$scales_fit)
    cat("\n")
    sink()
    sink(paste0(dQ_plots_path, "dQ_results_models", ".txt"), append = TRUE)
    cat(paste0("==== ", pred_model_list[[i]]$name, ": ===="), "\n")
    cat(paste0("Quantile levels: ", paste0(prob_lvls_names, collapse = " | ")), "\n")
    cat(paste0("dQ_Empirical: ", "\n")) 
    print(pred_model_list[[i]]$dQ_Empirical)
    cat(paste0("dQ_GPD_safeprofile: ", "\n")) 
    print(pred_model_list[[i]]$dQ_GPD_safeprofile)
    cat(paste0("dQ_GPD_profile: ", "\n")) 
    print(pred_model_list[[i]]$dQ_GPD_profile)
    cat(paste0("dQ_GPD_boot: ", "\n")) 
    print(pred_model_list[[i]]$dQ_GPD_boot)
    cat(paste0("dQ_GPD_delta: ", "\n")) 
    print(pred_model_list[[i]]$dQ_GPD_delta)
    if (do_all_dQ_methods) {
      cat(paste0("dQ_GPD_profile_naive: ", "\n")) 
      print(pred_model_list[[i]]$dQ_GPD_profile_naive)
      cat(paste0("dQ_GPD_max: ", "\n")) 
      print(pred_model_list[[i]]$dQ_GPD_max)
    }
    cat(paste0("dQ_GPD_simple: ", "\n")) 
    print(pred_model_list[[i]]$dQ_GPD_simple)
    cat("\n")
    sink()
  }

  # Save
  safe_save_rds(pred_model_list, paste0(save_path, "checkpoints/", "pred_model_list_final_nyc", n_years_cal, "_lvls_", prob_lvls_name_str, ".rds"))
} else {
  # Load
  cat("Loading existing conformalized results!\n")
  pred_model_list <- readRDS(paste0(save_path, "checkpoints/", "pred_model_list_final_nyc", n_years_cal, "_lvls_", prob_lvls_name_str, ".rds"))
}



res_tibble <- foreach(i = seq_along(pred_model_list), .combine = dplyr::bind_rows) %do% {
  cei <- pred_model_list[[i]]
  tmp_tibble <- foreach(j = seq_along(prob_lvls_PI), .combine = dplyr::bind_rows) %do% {
    tibble::tibble(
      name = cei$name, conf_lvl = prob_lvls_names[j], n_years_cal = n_years_cal,
      covr_Pred = mean(y_test[seq_len + (1:n_test)] <= cei$preds_test[, j]),
      dQ_Empirical_min = min(cei$dQ_Empirical[, j]),
      dQ_Empirical_mean = mean(cei$dQ_Empirical[, j]),
      dQ_Empirical_max = max(cei$dQ_Empirical[, j]),
      covr_Empirical = mean(y_test[seq_len + (1:n_test)] <= cei$Cpred_Empirical[, j]),
      dQ_GPD_safeprofile_min = min(cei$dQ_GPD_safeprofile[, j]),
      dQ_GPD_safeprofile_mean = mean(cei$dQ_GPD_safeprofile[, j]),
      dQ_GPD_safeprofile_max = max(cei$dQ_GPD_safeprofile[, j]),
      covr_GPD_safeprofile = mean(y_test[seq_len + (1:n_test)] <= cei$Cpred_GPD_safeprofile[, j]),
      dQ_GPD_boot_min = min(cei$dQ_GPD_boot[, j]),
      dQ_GPD_boot_mean = mean(cei$dQ_GPD_boot[, j]),
      dQ_GPD_boot_max = max(cei$dQ_GPD_boot[, j]),
      covr_GPD_boot = mean(y_test[seq_len + (1:n_test)] <= cei$Cpred_GPD_boot[, j]),
      dQ_GPD_profile_min = min(cei$dQ_GPD_profile[, j]),
      dQ_GPD_profile_mean = mean(cei$dQ_GPD_profile[, j]),
      dQ_GPD_profile_max = max(cei$dQ_GPD_profile[, j]),
      covr_GPD_profile = mean(y_test[seq_len + (1:n_test)] <= cei$Cpred_GPD_profile[, j]),
      dQ_GPD_delta_min = min(cei$dQ_GPD_delta[, j]),
      dQ_GPD_delta_mean = mean(cei$dQ_GPD_delta[, j]),
      dQ_GPD_delta_max = max(cei$dQ_GPD_delta[, j]),
      covr_GPD_delta = mean(y_test[seq_len + (1:n_test)] <= cei$Cpred_GPD_delta[, j]),
      dQ_GPD_profile_naive_min = if (do_all_dQ_methods) {
        min(cei$dQ_GPD_profile_naive[, j])
      },
      dQ_GPD_profile_naive_mean = if (do_all_dQ_methods) {
        mean(cei$dQ_GPD_profile_naive[, j])
      },
      dQ_GPD_profile_naive_max = if (do_all_dQ_methods) {
        max(cei$dQ_GPD_profile_naive[, j])
      },
      covr_GPD_profile_naive = if (do_all_dQ_methods) {
        mean(y_test[seq_len + (1:n_test)] <= cei$Cpred_GPD_profile_naive[, j])
      },
      dQ_GPD_max_min = if (do_all_dQ_methods) {
        min(cei$dQ_GPD_max[, j])
      },
      dQ_GPD_max_mean = if (do_all_dQ_methods) {
        mean(cei$dQ_GPD_max[, j])
      },
      dQ_GPD_max_max = if (do_all_dQ_methods) {
        max(cei$dQ_GPD_max[, j])
      },
      covr_GPD_max = if (do_all_dQ_methods) {
        mean(y_test[seq_len + (1:n_test)] <= cei$Cpred_GPD_max[, j])
      },
      dQ_GPD_simple_min = min(cei$dQ_GPD_simple[, j]),
      dQ_GPD_simple_mean = mean(cei$dQ_GPD_simple[, j]),
      dQ_GPD_simple_max = max(cei$dQ_GPD_simple[, j]),
      covr_GPD_simple = mean(y_test[seq_len + (1:n_test)] <= cei$Cpred_GPD_simple[, j]),
      covr_Expected = prob_lvls_PI[j],
      scales_fit_min = min(cei$scales_fit[, j], na.rm = TRUE),
      scales_fit_mean = mean(cei$scales_fit[, j], na.rm = TRUE),
      scales_fit_max = max(cei$scales_fit[, j], na.rm = TRUE),
      shapes_fit_min = min(cei$shapes_fit[, j], na.rm = TRUE),
      shapes_fit_mean = mean(cei$shapes_fit[, j], na.rm = TRUE),
      shapes_fit_max = max(cei$shapes_fit[, j], na.rm = TRUE)
    )
  }
  tmp_tibble
}
rm(tmp_tibble)
filename <- paste0(dQ_plots_path, "results_dQ_CH", ".csv")
write_csv(res_tibble, file = filename)


cat("\nElapsed time (Conformalization):\n")
print(Sys.time() - start_time)


## ============= Quantile and exceedance proba prediction plots ==============

cat("\n======== PLOTS ========\n")

ids_endtest <- which(Dates == as.Date("1998-01-01")):which(Dates == as.Date("1998-12-31"))

date_exceedtest <- Dates[which(pred_model_list[["EQRN"]]$preds_test[, 8] < y_test[seq_len + (1:n_test)]) + n_trcal] # "1973-07-25"
ids_exceedtest <- which(Dates == as.Date("1973-01-01")):which(Dates == as.Date("1973-12-31"))

zoom_windows <- list( 
  list(name = "exceedtest", ind = ids_exceedtest, event = NULL, db = "3 month", dmb = "1 month")
)


for (k in seq_along(pred_model_list)) {
  cei <- pred_model_list[[k]]
  cat("Start: dQ plots for ", cei$name, "\n", sep = "")
  for (i in seq_along(zoom_windows)) {
    zw <- zoom_windows[[i]]
    check_directory(paste0(dQ_plots_path, "pred_dQ_", zw$name, "/", "secondary_plots/"), recursive = TRUE)

    j1 <- which(prob_lvls_PI == 0.999)
    j2 <- which(prob_lvls_PI == 0.9999)
    
    Cpred_list_2lvl <- list(
      list(dQ_Empirical = cei$Cpred_Empirical[zw$ind - n_trcal, j1], dQ_GPD_safeprofile = cei$Cpred_GPD_safeprofile[zw$ind - n_trcal, j1]),
      list(dQ_Empirical = cei$Cpred_Empirical[zw$ind - n_trcal, j2], dQ_GPD_safeprofile = cei$Cpred_GPD_safeprofile[zw$ind - n_trcal, j2])
    )

    p_dQ_zw_fm <- plot_pred_vs_dQpred_finalcomp_multi(list(c(cei$preds_test[zw$ind - n_trcal, j1]), c(cei$preds_test[zw$ind - n_trcal, j2])),
      dQ_list_list = NULL, # dQ_list_list=dQ_list_2lvl,
      Cpred_list_list = Cpred_list_2lvl, dQ_names = final_dQ_methods, lvl_names = c("0.999", "0.9999"),
      return_level_list = list(PoT_trcal_sECC[j1], PoT_trcal_sECC[j2]), # PoT_trcal_sEQR[j], PoT_trcal_sECC[j], #empquant_100yrl,
      PoT_quantile_list = list(NaN, NaN), empirical_quantile_list = list(NaN, NaN),
      y_lab = latex2exp::TeX(r'(Discharge $\[m^3s^{-1}\]$)'), y_obs = y_test[seq_len + (zw$ind) - n_trcal],
      Date_index = Dates[(zw$ind)], date_breaks = zw$db, date_minor_breaks = zw$dmb,
      event_dates = zw$event, legend.position = "none",
      colors_pdQ = c(my_palette$blue, my_palette$red, my_palette$green),
      linetypes_pdQ = c("solid", "solid", "solid")
    )
    if (save_plots) {
      save_myplot(
        plt = p_dQ_zw_fm, plt_nm = paste0(
          dQ_plots_path, "pred_dQ_", zw$name, "/",
          zw$name, "_", cei$name, "_multicomp_final_", prob_lvls_names[j1], "_", prob_lvls_names[j2], ".pdf"
        ), # "_", inf_string,
        width = mp_lwdt, height = 50, cairo = FALSE
      )
    } else {
      plot(p_dQ_zw_fm)
    }

    for (j in seq_along(prob_lvls_PI)) {
      if (do_all_dQ_methods) {
        Cpred_list_lvl <- list(
          dQ_Empirical = cei$Cpred_Empirical[zw$ind - n_trcal, j], dQ_GPD_safeprofile = cei$Cpred_GPD_safeprofile[zw$ind - n_trcal, j],
          dQ_GPD_profile_naive = cei$Cpred_GPD_profile_naive[zw$ind - n_trcal, j], dQ_GPD_profile = cei$Cpred_GPD_profile[zw$ind - n_trcal, j],
          dQ_GPD_boot = cei$Cpred_GPD_boot[zw$ind - n_trcal, j], dQ_GPD_delta = cei$Cpred_GPD_delta[zw$ind - n_trcal, j],
          dQ_GPD_max = cei$Cpred_GPD_max[zw$ind - n_trcal, j], dQ_GPD_simple = cei$Cpred_GPD_simple[zw$ind - n_trcal, j]
        )
      } else {
        Cpred_list_lvl <- list(
          dQ_Empirical = cei$Cpred_Empirical[zw$ind - n_trcal, j], dQ_GPD_safeprofile = cei$Cpred_GPD_safeprofile[zw$ind - n_trcal, j],
          dQ_GPD_profile = cei$Cpred_GPD_profile[zw$ind - n_trcal, j], dQ_GPD_boot = cei$Cpred_GPD_boot[zw$ind - n_trcal, j],
          dQ_GPD_delta = cei$Cpred_GPD_delta[zw$ind - n_trcal, j], dQ_GPD_simple = cei$Cpred_GPD_simple[zw$ind - n_trcal, j]
        )
      }

      p_dQ_zw_f <- plot_pred_vs_dQpred_finalcomp(c(cei$preds_test[zw$ind - n_trcal, j]),
        dQ_list = NULL, Cpred_list = Cpred_list_lvl, # dQ_list=dQ_list_lvl,
        dQ_names = final_dQ_methods, PoT_trcal_sECC[j], NaN, NaN, # PoT_trcal_sEQR[j], PoT_trcal_sECC[j], #empquant_100yrl,
        y_lab = latex2exp::TeX(r'(Discharge $\[m^3s^{-1}\]$)'), y_obs = y_test[seq_len + (zw$ind) - n_trcal],
        Date_index = Dates[(zw$ind)], date_breaks = zw$db, date_minor_breaks = zw$dmb,
        event_dates = zw$event, legend.position = "none",
        colors_pdQ = c(my_palette$blue, my_palette$red, my_palette$green),
        linetypes_pdQ = c("solid", "solid", "solid")
      )
      if (!do_only_main_plt) {
        p_dQ_zw_c <- plot_pred_vs_dQpred_multi(c(cei$preds_test[zw$ind - n_trcal, j]),
          dQ_list = NULL, Cpred_list = Cpred_list_lvl, # dQ_list=dQ_list_lvl,
          dQ_names = select_dQ_methods, PoT_trcal_sEQR[j], PoT_trcal_sECC[j], NaN, # empquant_100yrl,
          y_lab = latex2exp::TeX(r'(Discharge $\[m^3s^{-1}\]$)'), y_obs = y_test[seq_len + (zw$ind) - n_trcal],
          Date_index = Dates[(zw$ind)], date_breaks = zw$db, date_minor_breaks = zw$dmb,
          event_dates = zw$event, legend.position = "none", color_met = my_palette$blue
        )
        p_dQ_zw_a <- plot_pred_vs_dQpred_multi(c(cei$preds_test[zw$ind - n_trcal, j]),
          dQ_list = NULL, Cpred_list = Cpred_list_lvl, # dQ_list=dQ_list_lvl,
          dQ_names = names_dQ_methods, PoT_trcal_sEQR[j], PoT_trcal_sECC[j], NaN, # empquant_100yrl,
          y_lab = latex2exp::TeX(r'(Discharge $\[m^3s^{-1}\]$)'), y_obs = y_test[seq_len + (zw$ind) - n_trcal],
          Date_index = Dates[(zw$ind)], date_breaks = zw$db, date_minor_breaks = zw$dmb,
          event_dates = zw$event, legend.position = "none", color_met = my_palette$blue
        )
      }
      if (save_plots) {
        inf_string <- paste0(ifelse(vapply(final_dQ_methods, function(x) {
          is.infinite(cei[[x]][j])
        }, logical(1), USE.NAMES = FALSE),
        "I", "F"
        ), collapse = "")
        save_myplot(
          plt = p_dQ_zw_f, plt_nm = paste0(
            dQ_plots_path, "pred_dQ_", zw$name, "/",
            zw$name, "_", cei$name, "_comp_final_", prob_lvls_names[j], ".pdf"
          ), # "_", inf_string,
          width = mp_lwdt, height = 50, cairo = FALSE
        )
        if (!do_only_main_plt) {
          inf_string <- paste0(ifelse(vapply(select_dQ_methods, function(x) {
            is.infinite(cei[[x]][j])
          }, logical(1), USE.NAMES = FALSE),
          "I", "F"
          ), collapse = "")
          save_myplot(
            plt = p_dQ_zw_c, plt_nm = paste0(
              dQ_plots_path, "pred_dQ_", zw$name, "/", "secondary_plots/",
              zw$name, "_", cei$name, "_comp_select_", prob_lvls_names[j], ".pdf"
            ), # "_", inf_string,
            width = mp_lwdt, height = 50, cairo = FALSE
          )
          inf_string <- paste0(ifelse(vapply(names_dQ_methods, function(x) {
            is.infinite(cei[[x]][j])
          }, logical(1), USE.NAMES = FALSE),
          "I", "F"
          ), collapse = "")
          save_myplot(
            plt = p_dQ_zw_a, plt_nm = paste0(
              dQ_plots_path, "pred_dQ_", zw$name, "/", "secondary_plots/",
              zw$name, "_", cei$name, "_comp_all_", prob_lvls_names[j], ".pdf"
            ), # "_", inf_string,
            width = mp_lwdt, height = 50, cairo = FALSE
          )
        }
      } else {
        plot(p_dQ_zw_f)
        if (!do_only_main_plt) {
          plot(p_dQ_zw_c)
          plot(p_dQ_zw_a)
        }
      }
    }
  }
}

cat("\nElapsed time (dQ plots):\n")
print(Sys.time() - start_time)



## ============= Exceedence plots ==============


cat("Start: exceedence plots", "\n", sep = "")
for (k in seq_along(pred_model_list)) {
  cei <- pred_model_list[[k]]
  p_ex_dQf <- plot_exceedences_quantile_dQ_multi(cei$preds_test, cei,
    Cpred_type = "Cpred", dQ_names = final_dQ_methods,
    y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    met_name = cei$c, prop_inf_thresh = plt_inf_prop, log_scaling = FALSE,
    factorize = TRUE, nb_cols = 2, legend.position = "bottom"
  )
  p_ex_dQf_d <- plot_exceedences_quantile_dQ_multi_diff(cei$preds_test, cei,
    Cpred_type = "Cpred", dQ_names = final_dQ_methods,
    y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    met_name = cei$c, type_diff = "diff", ylim_ratio = 15, prop_inf_thresh = plt_inf_prop,
    log_scaling = FALSE, factorize = TRUE, nb_cols = 2, legend.position = "bottom"
  )
  p_ex_dQf_r <- plot_exceedences_quantile_dQ_multi_diff(cei$preds_test, cei,
    Cpred_type = "Cpred", dQ_names = final_dQ_methods,
    y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    met_name = cei$c, type_diff = "ratio", ylim_ratio = 15, prop_inf_thresh = plt_inf_prop,
    log_scaling = FALSE, factorize = TRUE, nb_cols = 2, legend.position = "bottom"
  )
  if (!do_only_main_plt) {
    p_ex_dQc <- plot_exceedences_quantile_dQ_multi(cei$preds_test, cei,
      Cpred_type = "Cpred", dQ_names = select_dQ_methods,
      y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
      met_name = cei$c, prop_inf_thresh = plt_inf_prop, log_scaling = FALSE,
      factorize = TRUE, nb_cols = 3, legend.position = "bottom"
    )
    p_ex_dQc_d <- plot_exceedences_quantile_dQ_multi_diff(cei$preds_test, cei,
      Cpred_type = "Cpred", dQ_names = select_dQ_methods,
      y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
      met_name = cei$c, type_diff = "diff", ylim_ratio = 15, prop_inf_thresh = plt_inf_prop,
      log_scaling = FALSE, factorize = TRUE, nb_cols = 3, legend.position = "bottom"
    )
    p_ex_dQc_r <- plot_exceedences_quantile_dQ_multi_diff(cei$preds_test, cei,
      Cpred_type = "Cpred", dQ_names = select_dQ_methods,
      y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
      met_name = cei$c, type_diff = "ratio", ylim_ratio = 15, prop_inf_thresh = plt_inf_prop,
      log_scaling = FALSE, factorize = TRUE, nb_cols = 3, legend.position = "bottom"
    )
    p_ex_dQa <- plot_exceedences_quantile_dQ_multi(cei$preds_test, cei,
      Cpred_type = "Cpred", dQ_names = names_dQ_methods,
      y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
      met_name = cei$c, prop_inf_thresh = plt_inf_prop, log_scaling = FALSE,
      factorize = TRUE, nb_cols = 4, legend.position = "bottom"
    )
    p_ex_dQa_da <- plot_exceedences_quantile_dQ_multi_diff(cei$preds_test, cei,
      Cpred_type = "Cpred", dQ_names = names_dQ_methods,
      y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
      met_name = cei$c, type_diff = "diff", ylim_ratio = 15, prop_inf_thresh = plt_inf_prop,
      log_scaling = FALSE, factorize = TRUE, nb_cols = 4, legend.position = "bottom"
    )
    p_ex_dQa_ra <- plot_exceedences_quantile_dQ_multi_diff(cei$preds_test, cei,
      Cpred_type = "Cpred", dQ_names = names_dQ_methods,
      y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
      met_name = cei$c, type_diff = "ratio", ylim_ratio = 15, prop_inf_thresh = plt_inf_prop,
      log_scaling = FALSE, factorize = TRUE, nb_cols = 4, legend.position = "bottom"
    )
  }
  if (save_plots) {
    inf_string_s <- paste(
      vapply(select_dQ_methods, function(x) {
        paste0(ifelse(is.infinite(cei[[x]]), "I", "F"), collapse = "")
      },
      character(1),
      USE.NAMES = FALSE
      ),
      collapse = "_"
    )
    inf_string_a <- paste(
      vapply(names_dQ_methods, function(x) {
        paste0(ifelse(is.infinite(cei[[x]]), "I", "F"), collapse = "")
      },
      character(1),
      USE.NAMES = FALSE
      ),
      collapse = "_"
    )
    save_myplot(
      plt = p_ex_dQf, plt_nm = paste0(dQ_calibr_path, cei$name, "_nb_exceed_PI_comp_final", ".pdf"), # "_", inf_string_s
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = p_ex_dQf_d, plt_nm = paste0(dQ_calibr_path, cei$name, "_nb_exceed_PI_comp_diff_final", ".pdf"), # "_", inf_string_s
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = p_ex_dQf_r, plt_nm = paste0(dQ_calibr_path, cei$name, "_nb_exceed_PI_comp_ratio_final", ".pdf"), # "_", inf_string_s
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    if (!do_only_main_plt) {
      save_myplot(
        plt = p_ex_dQc, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", cei$name, "_nb_exceed_PI_comp_select", ".pdf"), # "_", inf_string_s
        width = mp_wdth, height = mp_wdth, cairo = FALSE
      )
      save_myplot(
        plt = p_ex_dQc_d, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", cei$name, "_nb_exceed_PI_comp_diff_select", ".pdf"), # "_", inf_string_s
        width = mp_wdth, height = mp_wdth, cairo = FALSE
      )
      save_myplot(
        plt = p_ex_dQc_r, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", cei$name, "_nb_exceed_PI_comp_ratio_select", ".pdf"), # "_", inf_string_s
        width = mp_wdth, height = mp_wdth, cairo = FALSE
      )
      save_myplot(
        plt = p_ex_dQa, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", cei$name, "_nb_exceed_PI_comp_all", ".pdf"), # "_", inf_string_a
        width = mp_wdth, height = mp_wdth, cairo = FALSE
      )
      save_myplot(
        plt = p_ex_dQa_da, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", cei$name, "_nb_exceed_PI_comp_diff_all", ".pdf"), # "_", inf_string_a
        width = mp_wdth, height = mp_wdth, cairo = FALSE
      )
      save_myplot(
        plt = p_ex_dQa_ra, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", cei$name, "_nb_exceed_PI_comp_ratio_all", ".pdf"), # "_", inf_string_a
        width = mp_wdth, height = mp_wdth, cairo = FALSE
      )
    }
  } else {
    plot(p_ex_dQf)
    plot(p_ex_dQf_d)
    plot(p_ex_dQf_r)
    if (!do_only_main_plt) {
      plot(p_ex_dQc)
      plot(p_ex_dQc_d)
      plot(p_ex_dQc_r)
      plot(p_ex_dQa)
      plot(p_ex_dQa_da)
      plot(p_ex_dQa_ra)
    }
  }
}


if (do_all_EQR_methods) {
  cat("Start: exceedence comparison plots", "\n", sep = "")
  nex_plt_cf <- plot_exceedences_quantile_dQ_comp(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = final_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, nb_cols = 3, legend.position = "bottom"
  )
  nex_plt_cc <- plot_exceedences_quantile_dQ_comp(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = select_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, nb_cols = 2, legend.position = "bottom"
  )
  nex_plt_ca <- plot_exceedences_quantile_dQ_comp(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = names_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, nb_cols = 4, legend.position = "bottom"
  )
  nex_plt_df <- plot_exceedences_quantile_dQ_comp_diff(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = final_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, type_diff = "diff", ylim_ratio = 15, nb_cols = 3, legend.position = "bottom"
  )
  nex_plt_dc <- plot_exceedences_quantile_dQ_comp_diff(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = select_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, type_diff = "diff", ylim_ratio = 15, nb_cols = 2, legend.position = "bottom"
  )
  nex_plt_da <- plot_exceedences_quantile_dQ_comp_diff(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = names_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, type_diff = "diff", ylim_ratio = 15, nb_cols = 4, legend.position = "bottom"
  )
  nex_plt_rf <- plot_exceedences_quantile_dQ_comp_diff(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = final_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, type_diff = "ratio", ylim_ratio = 10, nb_cols = 3, legend.position = "bottom"
  )
  nex_plt_rc <- plot_exceedences_quantile_dQ_comp_diff(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = select_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, type_diff = "ratio", ylim_ratio = 10, nb_cols = 2, legend.position = "bottom"
  )
  nex_plt_ra <- plot_exceedences_quantile_dQ_comp_diff(pred_eqrn, pred_unc$predictions, # pred_semicond$predictions,
    pred_exqar, pred_gbex, pred_egam,
    pred_model_list[["EQRN"]], pred_model_list[["uncond"]], # pred_model_list[['semicond']],
    pred_model_list[["EQAR"]], pred_model_list[["GBEX"]], pred_model_list[["EGAM"]],
    Cpred_type = "Cpred", dQ_names = names_dQ_methods,
    y = y_test[seq_len + (1:n_test)], quantile_levels = prob_lvls_PI, quantile_lvl_names = prob_lvls_names,
    prop_inf_thresh = plt_inf_prop, type_diff = "ratio", ylim_ratio = 10, nb_cols = 4, legend.position = "bottom"
  )
  # plot(nex_plt_c)
  if (!is.null(save_path)) {
    save_myplot(
      plt = nex_plt_cf, plt_nm = paste0(dQ_calibr_path, "ALL_nb_exceed_PI_comp_final.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = nex_plt_cc, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", "ALL_nb_exceed_PI_comp_select.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = nex_plt_ca, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", "ALL_nb_exceed_PI_comp_all.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = nex_plt_df, plt_nm = paste0(dQ_calibr_path, "ALL_nb_exceed_PI_diff_final.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = nex_plt_dc, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", "ALL_nb_exceed_PI_diff_select.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = nex_plt_da, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", "ALL_nb_exceed_PI_diff_all.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = nex_plt_rf, plt_nm = paste0(dQ_calibr_path, "ALL_nb_exceed_PI_ratio_final.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = nex_plt_rc, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", "ALL_nb_exceed_PI_ratio_select.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
    save_myplot(
      plt = nex_plt_ra, plt_nm = paste0(dQ_calibr_path, "secondary_plots/", "ALL_nb_exceed_PI_ratio_all.pdf"),
      width = mp_wdth, height = mp_wdth, cairo = FALSE
    )
  }
}



end_time <- Sys.time()
cat("\nRun time:\n")
print(end_time - start_time)

