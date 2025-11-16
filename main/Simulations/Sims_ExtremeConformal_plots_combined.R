library(tidyverse)
library(here)
library(ggpubr)
source("./R/utils/utils.R")
source("./R/plotting_functions/plot_utils.R")
source("./R/plotting_functions/plot_functions.R")


## =============================== PARAMETERS ===============================

param_file <- "./main/parameters/sims_params_truth.R"
# param_file <- "./main/parameters/sims_params_EQRN.R"
# param_file <- "./main/parameters/sims_params_Linear.R"
# param_file <- "./main/parameters/sims_params_Uncond.R"

do_small_nc <- FALSE

show_plots <- FALSE
mets_show <- "select" # 'all' 'select' 'essential' 'minimal'

show_covr_Qpred <- TRUE # TRUE FALSE


## =============================== END PARAMETERS ===============================

source(param_file)
# save_path <- "./Results/test/"

prcnt2name <- function(p) {
  str_replace_all(as.character(p * 10), "[.]", "")
}

start_time <- Sys.time()

## ======== sims ========

lvl_names <- roundm(log10(1 - prob_lvls_PI), 2)

if (do_small_nc) {
  n_cal <- params_list$n_cal
  nc_pname <- "nc_all"
  qp_crop <- 0.95
} else {
  n_cal <- as.list(ceiling(10^seq(3, 4, 0.5)))
  nc_pname <- "nc_3_4"
  qp_crop <- 0.99
}

params_list$n_cal <- list(as.double(NA))

grid_l <- purrr::cross(params_list, .filter = NULL)


for (pars in grid_l) {

  param_time <- Sys.time()

  output <- list()
  # setup_string <-list()
  parameters <- list()
  covr_Qpred <- list()
  covr_Empirical <- list()
  covr_GPD_profile_naive <- list()
  covr_GPD_profile <- list()
  covr_GPD_boot <- list()
  covr_GPD_delta <- list()
  covr_GPD_max <- list()
  covr_GPD_simple <- list()

  scales_fit <- list()
  shapes_fit <- list()

  do_cov_Qpred <- show_covr_Qpred

  model_string <- paste0(pars$model,
    "_", pars$distr,
    paste0("_df", pars$df)[pars$distr != "gaussian"],
    collapse = "_"
  )

  model_folder <- paste0(save_path, model_string, "/")
  saves_folder <- paste0(model_folder, "saves/")

  pars_nc_string <- paste0(nc_pname,
    "_sb", pars$pred_spread_bias,
    "_ths", prcnt2name(pars$threshold_lvls_GPD_max[1]),
    "_", prcnt2name(last_elem(pars$threshold_lvls_GPD_max)),
    "_u", prcnt2name(pars$threshold_lvl_GPD_simple),
    "_", pars$alpha_correction, prcnt2name(pars$correction_prop),
    "_mo", pars$min_obs_GPD_max,
    "_apn", prcnt2name(pars$alpha_profile_naive),
    collapse = "_"
  )
  pars_nc_string <- str_replace_all(pars_nc_string, "[.]", "p")

  setup_string_nc <- paste0(model_string, "_", pars_nc_string)

  # combined_folder <- paste0(model_folder, 'combined_plots/')
  combined_folder <- paste0(model_folder, "combined_plots_", pars_nc_string, "/")
  check_directory(combined_folder)


  for (nci in seq_along(n_cal)) {
    pars_string <- paste0("nc", n_cal[[nci]],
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


    cat("======== Start: ", setup_string, " ========\n")

    RESULTS <- readRDS(paste0(saves_folder, "Results_", pars_string, ".rds"))


    output[[nci]] <- RESULTS$output
    # setup_string[[nci]] <- RESULTS$setup_string
    parameters[[nci]] <- RESULTS$parameters
    covr_Qpred[[nci]] <- RESULTS$covr_Qpred
    covr_Empirical[[nci]] <- RESULTS$covr_Empirical
    covr_GPD_profile_naive[[nci]] <- RESULTS$covr_GPD_profile_naive
    covr_GPD_profile[[nci]] <- RESULTS$covr_GPD_profile
    covr_GPD_boot[[nci]] <- RESULTS$covr_GPD_boot
    covr_GPD_delta[[nci]] <- RESULTS$covr_GPD_delta
    covr_GPD_max[[nci]] <- RESULTS$covr_GPD_max
    covr_GPD_simple[[nci]] <- RESULTS$covr_GPD_simple

    scales_fit[[nci]] <- RESULTS$scales_fit
    shapes_fit[[nci]] <- RESULTS$shapes_fit

    if (is.null(RESULTS$covr_Qpred)) {
      do_cov_Qpred <- FALSE # check forall inst. each time?
      covr_Qpred[[nci]] <- matrix(as.double(NA), nrow = nb_repet, ncol = length(prob_lvls_PI))
    } else {
      covr_Qpred[[nci]] <- RESULTS$covr_Qpred
    }

    cat("scales_fit:\n")
    print(scales_fit[[nci]])
    cat("shapes_fit:\n")
    print(shapes_fit[[nci]])

    colnames(covr_Qpred[[nci]]) <- paste0("1e", lvl_names)
    colnames(covr_Empirical[[nci]]) <- paste0("1e", lvl_names)
    colnames(covr_GPD_profile_naive[[nci]]) <- paste0("1e", lvl_names)
    colnames(covr_GPD_profile[[nci]]) <- paste0("1e", lvl_names)
    colnames(covr_GPD_boot[[nci]]) <- paste0("1e", lvl_names)
    colnames(covr_GPD_delta[[nci]]) <- paste0("1e", lvl_names)
    colnames(covr_GPD_max[[nci]]) <- paste0("1e", lvl_names)
    colnames(covr_GPD_simple[[nci]]) <- paste0("1e", lvl_names)
  }


  if (mets_show == "all") {
    covr_list <- list(
      covr_Empirical, covr_GPD_simple, covr_GPD_max, covr_GPD_delta,
      covr_GPD_boot, covr_GPD_profile_naive, covr_GPD_profile
    )
    met_names_covr <- c("Classical", "GPD simple", "GPD max", "GPD delta", "GPD bootst.", "GPD prof. naive", "GPD profile")
    mets_show_str <- "allmet"
    plt_panel_size <- 50
  } else if (mets_show == "select") {
    covr_list <- list(covr_Empirical, covr_GPD_simple, covr_GPD_delta, covr_GPD_boot, covr_GPD_profile)
    met_names_covr <- c("Classical", "GPD simple", "GPD delta", "GPD bootst.", "GPD profile")
    mets_show_str <- "selmet"
    plt_panel_size <- 40
  } else if (mets_show == "essential") {
    covr_list <- list(covr_Empirical, covr_GPD_simple, covr_GPD_profile)
    met_names_covr <- c("Classical", "GPD simple", "GPD CI")
    mets_show_str <- "essmet"
    plt_panel_size <- 30
  } else if (mets_show == "minimal") {
    covr_list <- list(covr_Empirical, covr_GPD_profile)
    met_names_covr <- c("Classical", "Extr. conform.")
    mets_show_str <- "minmet"
    plt_panel_size <- 25
  } else {
    stop("'mets_show' not recognized.")
  }

  if (do_cov_Qpred) {
    covr_list <- c(list(covr_Qpred), covr_list)
    met_names_covr <- c("Prediction", met_names_covr)
  }
  n_cal_names <- c(latex2exp::TeX(paste0("$n_c = ", n_cal, " $")))

  for (sep_by in c("conf_lvl", "method")) {
    for (fix_ax in c(TRUE, FALSE)) {

      # ==== COVERAGE PLOTS ====

      covr_plt <- plot_coverage_box_lvls_calsize(covr_list, met_names_covr,
        n_cal_names = n_cal_names, prob_lvls_PI = prob_lvls_PI, sep_by = sep_by,
        strip.position = "top", hide_ylab = FALSE, fixlims = fix_ax, outlier_p = 1, log_stretch = 0
      )
      if (show_plots) {
        plot(covr_plt)
      }
      save_myplot(covr_plt, paste0(
        combined_folder, "Coverage_by", sep_by, "_", mets_show_str,
        "_fx"[fix_ax], "_noQpred"[!do_cov_Qpred], ".pdf"
      ), width = plt_panel_size, height = plt_panel_size)

      covr_plt <- plot_coverage_box_lvls_calsize(covr_list, met_names_covr,
        n_cal_names = n_cal_names, prob_lvls_PI = prob_lvls_PI, sep_by = sep_by,
        strip.position = "top", hide_ylab = FALSE, fixlims = fix_ax, outlier_p = 1, log_stretch = 1e4
      )
      if (show_plots) {
        plot(covr_plt)
      }
      save_myplot(covr_plt, paste0(
        combined_folder, "Coverage_by", sep_by, "_", mets_show_str,
        "_ls1e4", "_fx"[fix_ax], "_noQpred"[!do_cov_Qpred], ".pdf"
      ), width = plt_panel_size, height = plt_panel_size)

      covr_plt <- plot_coverage_box_lvls_calsize(covr_list, met_names_covr,
        n_cal_names = n_cal_names, prob_lvls_PI = prob_lvls_PI, sep_by = sep_by,
        strip.position = "top", hide_ylab = FALSE, fixlims = fix_ax, outlier_p = 1, log_stretch = 1e5
      )
      if (show_plots) {
        plot(covr_plt)
      }
      save_myplot(covr_plt, paste0(
        combined_folder, "Coverage_by", sep_by, "_", mets_show_str,
        "_ls1e5", "_fx"[fix_ax], "_noQpred"[!do_cov_Qpred], ".pdf"
      ), width = plt_panel_size, height = plt_panel_size)
    }
  }


  entime_setup <- Sys.time()
  cat("\nRun time setup:\n")
  print(entime_setup - param_time)
  cat("==== End: ", setup_string_nc, " ====\n\n")
}


endtime <- Sys.time()
cat("\nTotal run time:\n")
print(endtime - start_time)

