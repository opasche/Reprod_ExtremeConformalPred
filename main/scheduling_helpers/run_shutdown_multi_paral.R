
# Olivier C. Pasche, University of Geneva, Jan 2021 (Olivier.Pasche@unige.ch).

# library(optparse)
library(here)
library(tidyverse)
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
source("./R/utils/utils.R")

parallel_strat <- "multisession"# "sequential", "multisession", "multicore"
# n_workers <- (parallelly::availableCores() - 1)# 12 #(availableCores() - 1) #PARAM
n_workers <- 7

# SCRIPTS TO RUN BEFORE SHUTTING DOWN THE MACHINE:
script_paths <- c(
  './main/z_run/z_01.R',
  './main/z_run/z_02.R',
  './main/z_run/z_03.R',
  './main/z_run/z_04.R',
  './main/z_run/z_05.R',
  './main/z_run/z_06.R',
  './main/z_run/z_07.R',
  './main/z_run/z_08.R',
  './main/z_run/z_09.R',
  './main/z_run/z_10.R',
  './main/z_run/z_11.R',
  './main/z_run/z_12.R',
  './main/z_run/z_13.R'
)

# Path and name of the log files containing the Rscript output and eventual errors
logfile_path <- here("last_run_shutdown_log.txt")
errfile_path <- here("last_run_shutdown_err.txt")
# Clean logs from last run
suppressWarnings(file.remove(logfile_path,errfile_path))

custom_error_raise <- function(condition, err_msg){
  if(condition){
    sink(errfile_path)
    cat("\n", err_msg, "\n")
    sink()
    stop(err_msg)
  }
}

start_time_rsm <- Sys.time()


`%fun%` <- set_doFuture_strategy(parallel_strat, n_workers=n_workers)

runtimes <- foreach(i=seq_along(script_paths), .errorhandling="stop", .combine=c) %fun% { #.errorhandling="remove" "stop", .combine=rbind
  script_path <- script_paths[i]
  
  logf <- here(paste0("./main/z_run/last_run_shutdown_log_", i, ".txt"))
  errf <- here(paste0("./main/z_run/last_run_shutdown_err_", i, ".txt"))
  # Clean logs from last run
  suppressWarnings(file.remove(logf,errf))
  
  custom_error_raise(is.null(script_path),
                     "Must specify script_path to 'cluster_run_shutdown' via the 'Rscript' command option flag -s or --script_path.")

  # Path is relative to the project home directory
  script_path <- here::here(script_path)

  custom_error_raise(!file.exists(script_path),
                     "Specified script_path passed to 'cluster_run_shutdown' via the 'Rscript' command does not exist.")

  # Try to run the desired script, logging its output and eventual errors
  sink(logf)
  start_time_crs <- Sys.time()
  try(source(script_path), outFile=errf)
  # ee <- new.env()
  # try(sys.source(script_path, envir=ee), outFile=errf)
  # rm(ee)
  # gc(verbose=FALSE)
  end_time_crs <- Sys.time()
  cat("\nRun time (",script_path,"):\n")
  print(end_time_crs - start_time_crs)
  sink()


  cat("\nRun time (",script_path,"):\n")
  print(end_time_crs - start_time_crs)
  end_time_crs - start_time_crs
}

end_time_rsm <- Sys.time()
sink(logfile_path, append=FALSE)
cat("\nRun time (run_shutdown_multi.R):\n")
print(end_time_rsm - start_time_rsm)
sink()

end_doFuture_strategy()


cat("\nRun time (run_shutdown_multi.R):\n")
print(end_time_rsm - start_time_rsm)


cat("\nShutting down!...\n")

# Wait for 2 mins and then shutdown the machine
Sys.sleep(120)
system('shutdown -t 30 -s')# For Windows
# system('sudo poweroff')# For Linux (with non-root sudo user)

#source('./main/run_shutdown_multi.R')
