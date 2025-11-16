## =============================== PARAMETERS ===============================
save_path <- "Results/Switzerland/CH_rivers_analysis_p8_p9999_W/"
save_plots <- TRUE
do_individual_plots <- FALSE # deprecated
do_only_main_plt <- FALSE
force_refit <- FALSE
do_all_EQR_methods <- TRUE

seedR <- 0
seedGRF <- 1
seedT <- seedR
seedConfstart <- 2

# PARAM: Data
Y_name <- c("station_62")
X_disch_names <- c("station_43")
precip_names <- c("LTB", "BRZ", "MER", "THU", "GHS", "BEP")
use_stl_remainder <- FALSE
use_mean_precip <- FALSE
# prop_test <- 2/3
# prop_valid <- 1/4
test_endtime <- as.Date("1999-04-02") # as.Date("1999-04-02") NULL as.Date("1999-05-02")

# PARAM: General
intermediate_method <- "qrn"
interm_lvl <- 0.8
alpha_predict_PI <- 10^seq(-1, -4, -0.5) # 10^seq(-1,-4,-0.5) 10^seq(-3,-5,-0.5)
prob_lvls_predict <- c(0.8, 1 - alpha_predict_PI) # c(0.8,1-10^seq(-1,-4,-0.5)) c(0.99,0.999,0.9999)
years_return <- c(100)
# q_levels_nex <- 1-(1e-1*(10^seq(0,-3,-0.5)))
# alpha_PI <- 10^seq(-3,-5,-0.5)
# prob_lvls_PI <- 1-alpha_PI
p_daily_yr <- (1 - 1 / (years_return * 365.25)) # corresponding to 100y event
prob_lvls_PI <- c(prob_lvls_predict) # , p_daily_yr)
# prob_lvls_names <- c(as.character(roundm(prob_lvls_predict, 4))) #, paste0(years_return,'y'))
prob_lvls_names <- c("0.8", "0.9", "0.97", "0.99", "0.997", "0.999", "0.9997", "0.9999") # , paste0(years_return,'y'))

# PARAM: Conformal
threshold_lvl_GPD_simple <- 0.95
alpha_correction <- "Sidak" # 'Bonferroni' 'Sidak'
correction_prop <- 0.5
alpha_profile_naive <- 0.01
threshold_lvls_GPD_max <- seq(0.8, 0.98, 0.01)
min_obs_GPD_max <- 20

do_all_dQ_methods <- FALSE
if (do_all_dQ_methods) {
  names_dQ_methods <- c(
    "dQ_Empirical", "dQ_GPD_safeprofile", "dQ_GPD_profile_naive", "dQ_GPD_profile",
    "dQ_GPD_boot", "dQ_GPD_delta", "dQ_GPD_max", "dQ_GPD_simple"
  )
} else {
  names_dQ_methods <- c(
    "dQ_Empirical", "dQ_GPD_safeprofile", "dQ_GPD_profile",
    "dQ_GPD_boot", "dQ_GPD_delta", "dQ_GPD_simple"
  )
}
select_dQ_methods <- c("dQ_Empirical", "dQ_GPD_boot", "dQ_GPD_profile")
final_dQ_methods <- c("dQ_Empirical", "dQ_GPD_safeprofile")

n_years_cal <- 10 # 5 # 7
# n_cal = as.list(ceiling(10^seq(2, 4, 0.5))), #as.list(ceiling(10^seq(2, 5, 0.5))),
# train: 21y cal&test: 48y
# "1930-01-01" train "1951-04-02" calibr "1958-05-02" test test_endtime
# "1930-01-01" train "1951-04-02" calibr "1958-04-02" test test_endtime

# PARAM: weighted conformal
nb_yearly_blocks <- 24

# Params: QRNN
interm_path <- "saves/QRN/Switzerland/qrn_intermediate_quantile_best/"
par_qrn <- list(
  nb_fits = 3,
  rnn_type = "lstm",
  num_layers = 2,
  hidden_size = 256,
  p_drop = 0,
  L2_pen = 1e-6,
  seq_len = 10,
  learning_rate = 1e-3,
  n_epochs = 1e3,
  batch_size = 256,
  lr_decay = 0.4,
  patience_decay = 5,
  min_lr = 1e-5,
  patience_stop = 20,
  scale_features = TRUE,
  tol = 1e-4
)

# ============== Params: EQRN ==============
path_eqrn <- "saves/EQRN/Switzerland/EQRN_gridsearch_sf/"
par_eqrn <- list(
  nb_fits = 3,
  shape_fixed = TRUE,
  rnn_type = "lstm",
  num_layers = 2,
  hidden_size = 16,
  p_drop = 0,
  intermediate_q_feature = TRUE,
  L2_pen = 1e-6,
  shape_penalty = 0,
  seq_len = par_qrn$seq_len,
  learning_rate = 1e-3,
  scale_features = TRUE,
  orthogonal_gpd = TRUE,
  n_epochs = 1000,
  batch_size = 256,
  lr_decay = 0.4,
  patience_decay = 5,
  min_lr = 1e-5,
  patience_stop = 20,
  patience_lag = 5,
  tol = 1e-5
)

# Params: GRF
grf_pars <- list(
  timedep = par_qrn$seq_len,
  num.trees = 5e3,
  quantiles_fit = c(0.1, 0.5, 0.9),
  sample.fraction = 0.5,
  # mtry = min(ceiling(sqrt(p) + 20), p),
  min.node.size = 5, # 5
  honesty = TRUE,
  honesty.fraction = 0.5,
  honesty.prune.leaves = TRUE,
  alpha = 0.05,
  imbalance.penalty = 0
)

# Params: gbex
interm_method_otherEQR <- intermediate_method
gbex_params <- list(
  B = 1293,
  lambda = NULL,
  lambda_ratio = 5,
  lambda_scale = 0.01,
  depth = c(2, 1),
  sf = 0.75,
  intermediate_q_feature = TRUE,
  scale_features = FALSE
)

# Params: egam
egam_params <- list(
  model_shape = FALSE,
  intermediate_q_feature = gbex_params$intermediate_q_feature,
  scale_features = gbex_params$scale_features
)

# Params: EXQAR
exqar_params <- list(
  delta1 = 1 - interm_lvl,
  delta2 = "default"
)

# Events and dates
ids_2005 <- 10349 + (17227:17333)
date_2005_first <- as.Date("2005-08-22")
date_2005_flood <- as.Date("2005-08-23")
ids_datplt <- 10349 + (1340:3165)

# Plots
plt_inf_prop <- 0.5
mp_lwdt <- 150
mp_lhgt <- 30
mp_wdth <- 60
ap_wdth <- 210
ap_hght <- 82

## =============================== END PARAMETERS ===============================
