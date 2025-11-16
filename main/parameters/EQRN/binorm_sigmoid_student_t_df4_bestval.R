
## =============================== PARAMETERS ===============================

seedGRF <- 1
seedT <- 0
options(torch.old_seed_behavior=TRUE)
force_refit <- FALSE

# PARAM: General
intermediate_method <- "oracle"
interm_lvl = 0.8

# Params: GRF
p_grf <- 10
grf_params <- list(
  num.trees = 5e3,
  quantiles_fit = c(0.1, 0.5, 0.9),
  sample.fraction = 0.5,
  mtry = min(ceiling(sqrt(p_grf) + 20), p_grf),
  min.node.size = 5,
  honesty = TRUE,
  honesty.fraction = 0.5,
  honesty.prune.leaves = TRUE,
  alpha = 0.05,
  imbalance.penalty = 0
)

# Params: EQRN
# path_eqrn <- paste0("Results/iid/EQRN_best_models_saves/",model,"/",intermediate_method,"/")#save_path
eqrn_params <- list(
  nb_restart = 3,
  shape_fixed=FALSE,
  net_structure=c(128,128,128),
  hidden_fct=torch_tanh,
  p_drop=0,
  intermediate_q_feature=TRUE,
  learning_rate=1e-4,
  L2_pen=1e-5,
  shape_penalty=0,
  scale_features=TRUE,
  orthogonal_gpd=TRUE,
  n_epochs=1000,
  batch_size=256,
  lr_decay=0.4,
  patience_decay=5,
  min_lr=1e-5,
  patience_stop=20,
  hid_f_str = "tanh",
  lr_str = "lrd4"
)


# Params: gbex
gbex_params <- list(
  B=544,
  lambda=NULL,
  lambda_ratio=5,
  lambda_scale=0.01,
  depth=c(1,1),
  sf=0.75,
  intermediate_q_feature=TRUE,
  scale_features=FALSE)

# Params: egam
egam_params <- list(
  model_shape=TRUE,
  intermediate_q_feature=gbex_params$intermediate_q_feature,
  scale_features=gbex_params$scale_features)

## =============================== END PARAMETERS ===============================
