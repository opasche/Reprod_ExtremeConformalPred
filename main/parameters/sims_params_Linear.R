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
source("./R/utils/utils.R")
source("./R/simulation_functions/model_functions.R")
library(ExtremeCI) # custom profile CI and MLE routines
library(ExtremeConformal)

## =============================== PARAMETERS ===============================

EQR_method_name <- "Linear"

save_path <- paste0("./Results/Simulations/", EQR_method_name, "/latest/")
save_plots <- TRUE

# EQR_params_folder <- paste0("./main/parameters/", EQR_method_name, "/")
# EQR_model_saves_folder <- "./saves/"
EQRLin_threshold_lvl <- 0.95
EQR_lin_do_shape <- FALSE

seed_repet <- 0
seed_test <- 1
seed_train <- 21

# PARAM: General
# prob_lvls_PI_steps <- c(0.995,0.999,0.9995,0.9999)
alpha_PI <- 10^seq(-3, -5, -0.5)
prob_lvls_PI <- 1 - alpha_PI
nb_repet <- 100
n_test <- 1e6
n_train <- 1000
test_data <- "halton" # "halton", "grid", "uniform"

params_list <- list(
  # PARAM: Data
  n_cal = as.list(ceiling(10^seq(2, 4, 0.5))), # as.list(ceiling(10^seq(2, 5, 0.5))),
  # n_cal = list(100,1000),
  p = list(10),
  model = list("binorm_sigmoid"), # "binorm_sigmoid", "cosnorm_sigmoid", "cosnorm2d_sigmoid"
  distr = list("student_t", "gaussian"), # "student_t", "gaussian", "pareto"
  # model = list("binorm_sigmoid", "cosnorm_sigmoid"),# "binorm_sigmoid", "cosnorm_sigmoid", "cosnorm2d_sigmoid"
  # distr = list("student_t", "gaussian"), # "student_t", "gaussian", "pareto"
  df = list(4),

  # PARAM: preds
  pred_bias = list(0),
  pred_spread_bias = list(1),

  # PARAM: method
  threshold_lvl_GPD_simple = list(0.95),
  alpha_correction = list("Sidak"), # 'Bonferroni' 'Sidak'
  correction_prop = list(0.5),
  threshold_lvls_GPD_max = list(seq(0.8, 0.95, 0.01)),
  min_obs_GPD_max = list(10),
  alpha_profile_naive = list(0.01)
)

# max_empirical <- 1-1/(n_cal+1)

# Plots
mp_lwdt <- 150
mp_lhgt <- 30
mp_wdth <- 60
ap_wdth <- 210
ap_hght <- 82


## =============================== END PARAMETERS ===============================
