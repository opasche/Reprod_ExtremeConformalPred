library(tidyverse)
library(stringr)
library(here)
library(ggpubr)
# library(EQRN)
# library(ExtremeCI) # custom profile CI and MLE routines
# library(ExtremeConformal)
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

n_years_cal <- 3:15 

safeprofile_type <- "boot" # 'boot' 'max_boot_delta'

reload_file <- NULL
# reload_file <- 'results_dQ_CH_combined_safeprofile_boot_hand.csv'


## =============================== END PARAMETERS ===============================

cat("\n======== Setup and Merging tables ========\n")

prob_lvls_name_str <- str_replace_all(paste0(prob_lvls_names, collapse = "_"), "[.]", "p")

set.seed(seedR)
dQ_plots_paths <- paste0(save_path, "dQ_plots_nyc", n_years_cal, "_lvls_", prob_lvls_name_str, "/")
dQ_calibr_path <- paste0(dQ_plots_paths, "dQ_calibration/")
combine_path <- paste0(
    save_path, "dQ_plots_combined_nyc", n_years_cal[1], "_", last_elem(n_years_cal),
    "_lvls_", prob_lvls_name_str, "/"
)
check_directory(combine_path, recursive = TRUE)

# For English month names in plots:
Sys.setlocale("LC_TIME", "English_UK")

start_time <- Sys.time()

nb_lvls <- length(prob_lvls_PI)

if (is.null(reload_file)) {
    res_tibble <- foreach(path = dQ_plots_paths, .combine = bind_rows) %do% {
        filenamei <- paste0(path, "results_dQ_CH", ".csv")
        read_csv(filenamei)
    }

    filename <- paste0(combine_path, "results_dQ_CH_combined_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    write_csv(res_tibble, file = filename)
} else {
    filename <- paste0(combine_path, reload_file)
    res_tibble <- read_csv(filename)
}

res_tibble <- res_tibble %>% filter(name != "GRF")
res_tibble <- res_tibble %>% mutate(conf = covr_Expected)


res_tibble <- res_tibble %>%
    mutate(name = stringr::str_replace_all(name, c(
        "reqrn" = "EQRN", "semicond" = "Semi-cond", "uncond" = "Uncond",
        "gbex" = "GBEX", "egam" = "EGAM", "exqar" = "EXQAR"
    ))) %>%
    mutate(name = factor(name, levels = c("EQRN", "GBEX", "EGAM", "EXQAR", "Semi-cond", "Uncond")))

rpx <- function(x) {
    o <- str_replace_all(x, "covr_", "")
    o <- str_replace_all(o, "dQ_", "")
    return(o)
}

met_names_transl <- c("Pred" = "Prediction", "Empirical" = "Classical", "_" = " ", "GPD norm" = "GPD delta")

if (do_all_dQ_methods) {
    covr_vars <- c(
        "covr_Pred", "covr_Empirical", "covr_GPD_safeprofile", "covr_GPD_boot", "covr_GPD_profile",
        "covr_GPD_profile_naive", "covr_GPD_delta", "covr_GPD_max", "covr_GPD_simple",
        "covr_Expected"
    )
    covr_all <- c(
        "covr_Pred", "covr_Empirical", "covr_GPD_boot", "covr_GPD_profile",
        "covr_GPD_profile_naive", "covr_GPD_delta", "covr_GPD_max", "covr_GPD_simple",
        "covr_Expected"
    )
} else {
    covr_vars <- c(
        "covr_Pred", "covr_Empirical", "covr_GPD_safeprofile", "covr_GPD_boot", "covr_GPD_profile",
        "covr_GPD_delta", "covr_GPD_simple", "covr_Expected"
    )
    covr_all <- c(
        "covr_Pred", "covr_Empirical", "covr_GPD_boot", "covr_GPD_profile",
        "covr_GPD_delta", "covr_GPD_simple", "covr_Expected"
    )
}
covr_select <- c("covr_Pred", "covr_Empirical", "covr_GPD_boot", "covr_GPD_profile", "covr_Expected")
covr_final <- c("covr_Pred", "covr_Empirical", "covr_GPD_safeprofile", "covr_Expected")


if (do_all_dQ_methods) {
    dQ_vars <- c(
        "dQ_Empirical", "dQ_GPD_safeprofile", "dQ_GPD_boot", "dQ_GPD_profile",
        "dQ_GPD_profile_naive", "dQ_GPD_delta", "dQ_GPD_max", "dQ_GPD_simple"
    )
    dQ_all <- c(
        "dQ_Empirical", "dQ_GPD_boot", "dQ_GPD_profile",
        "dQ_GPD_profile_naive", "dQ_GPD_delta", "dQ_GPD_max", "dQ_GPD_simple"
    )
} else {
    dQ_vars <- c(
        "dQ_Empirical", "dQ_GPD_safeprofile", "dQ_GPD_boot", "dQ_GPD_profile",
        "dQ_GPD_delta", "dQ_GPD_simple"
    )
    dQ_all <- c(
        "dQ_Empirical", "dQ_GPD_boot", "dQ_GPD_profile",
        "dQ_GPD_delta", "dQ_GPD_simple"
    )
}
dQ_select <- c("dQ_Empirical", "dQ_GPD_boot", "dQ_GPD_profile")
dQ_final <- c("dQ_Empirical", "dQ_GPD_safeprofile")


colors_list <- c(
    my_palette$red, my_palette$blue, my_palette$green, my_palette$yellow,
    my_palette$pink, my_palette$light_blue, my_palette$grey, my_palette$background
)

colors_mets <- c(
    Expected = "black", Pred = my_palette$grey, GPD_safeprofile = my_palette$green,
    Empirical = my_palette$red, GPD_boot = my_palette$green, GPD_profile = my_palette$blue,
    GPD_profile_naive = my_palette$light_blue, GPD_delta = my_palette$yellow,
    GPD_max = my_palette$pink, GPD_simple = my_palette$pink
)

linetypes_mets <- c(
    Expected = "solid", Pred = "dotted", GPD_safeprofile = "solid",
    Empirical = "dashed", GPD_boot = "dashed", GPD_profile = "dashed",
    GPD_profile_naive = "dashed", GPD_delta = "dashed",
    GPD_max = "dashed", GPD_simple = "dashed"
)

colors_mets_f <- c(
    "Expected" = "black", "Prediction" = my_palette$blue,
    "Classical" = my_palette$red, "GPD safeprofile" = my_palette$green
)

linetypes_mets_f <- c(
    "Expected" = "solid", "Prediction" = "dotted",
    "Classical" = "dashed", "GPD safeprofile" = "solid"
)

covr_tibble <- res_tibble %>%
    select(-all_of(paste0(dQ_vars, "_min"))) %>% 
    select(-all_of(paste0(dQ_vars, "_mean"))) %>%
    select(-all_of(paste0(dQ_vars, "_max"))) %>%
    rename_all(~ str_replace_all(., "covr_", "")) %>%
    tidyr::gather(key = "Method", value = "Coverage", all_of(rpx(covr_vars)), factor_key = TRUE)

dQ_tibble <- res_tibble %>%
    select(-all_of(covr_vars)) %>% 
    select(-all_of(paste0(dQ_vars, "_min"))) %>%
    select(-all_of(paste0(dQ_vars, "_max"))) %>%
    rename_all(~ str_replace_all(., "dQ_", "")) %>%
    rename_all(~ str_replace_all(., "scales_fit_mean", "scales_fit_mnn")) %>%
    rename_all(~ str_replace_all(., "shapes_fit_mean", "shapes_fit_mnn")) %>%
    rename_all(~ str_replace_all(., "_mean", "")) %>%
    rename_all(~ str_replace_all(., "scales_fit_mnn", "scales_fit_mean")) %>%
    rename_all(~ str_replace_all(., "shapes_fit_mnn", "shapes_fit_mean")) %>%
    tidyr::gather(key = "Method", value = "dQ_mean", all_of(rpx(dQ_vars)), factor_key = TRUE)

res_tibble_long <- full_join(covr_tibble, dQ_tibble, by = colnames(covr_tibble)[1:(ncol(covr_tibble) - 1)])
res_tibble_long[(res_tibble_long$Method == "Pred"), "dQ_mean"] <- 0

res_tibble_long <- res_tibble_long %>%
    mutate(Finiteness = ifelse(is.infinite(dQ_mean), "Infinite", "Finite")) %>%
    mutate(Finiteness = factor(Finiteness, levels = c("Finite", "Infinite")))
res_tibble_long[is.na(res_tibble_long$dQ_mean), "Finiteness"] <- NA



cat("\n======== Plot ========\n")

res_tibble_long %>%
    filter(Method %in% rpx(covr_final)) %>%
    filter(substr(Method, 1, 4) != "GPD_" | conf > threshold_lvl_GPD_simple) %>%
    filter(conf_lvl %in% c(0.9, 0.99, 0.997, 0.999, 0.9997, 0.9999)) %>%
    filter(name != "Semi-cond" & name != "Semi-cond") %>%
    mutate(Method = stringr::str_replace_all(Method, met_names_transl)) %>%
    # mutate(Method = factor(Method, levels=covr_vars)) %>%
    ggplot(aes(x = n_years_cal, y = Coverage, group = Method, color = Method, linetype = Method, shape = Finiteness)) +
    geom_line() +
    geom_point(size = 2) +
    scale_linetype_manual(values = linetypes_mets_f) +
    scale_color_manual(values = colors_mets_f) +
    scale_shape_manual(values = c("Finite" = 16, "Infinite" = 4), na.translate = FALSE) + # , na.value=8) + # 16 1, 13 4
    facet_grid(rows = vars(conf_lvl), cols = vars(name), scales = "free") + # "fixed" "free_x" +
    # scale_x_continuous(breaks=seq(0.5, 1, 0.05), labels=scales::percent_format(accuracy=1)) +
    # scale_x_continuous(expand=c(0.02,0)) +
    labs(title = NULL, x = "Calibration size (years)", y = "Test coverage", color = NULL, linetype = NULL, shape = NULL) +
    theme(legend.position = "bottom") -> p_covr

# plot(p_covr)
save_myplot(
    plt = p_covr, plt_nm = paste0(combine_path, "dQ_CH_combined_covr_final", ".pdf"),
    width = mp_wdth / 2, height = mp_wdth / 2, cairo = FALSE
)



end_time <- Sys.time()
cat("\nRun time:\n")
print(end_time - start_time)
