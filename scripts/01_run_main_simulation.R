# Main simulation
# Run from the repository root after sourcing config, population, and methods.


gammas <- c(0, 0.5, 1)     # was c(0, 0.5, 1.5)
CAL_TOL    <- 1e-8             # use the value that produced the reported tables
MAX_ITER   <- 100              # likewise
BOUND_TOL  <- 1e-10            # tolerance for checking L*d <= w <= U*d
source("R/packages.R") 
source("R/config.R")
source("R/generate_population.R")
source("R/calibration_function_revised.R")


if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
}

results <- lapply(gammas, function(g) {
  run_design(
    g,
    n = main_n,
    lo = main_lo,
    up = main_up,
    B = main_B,
    time_R = main_time_R,
    time_reps = main_time_reps
  )
})
names(results) <- paste0("gamma=", gammas)

dir.create("results", showWarnings = FALSE, recursive = TRUE)
saveRDS(results, "results/all_results_l2_calibration_MS.rds")

message("Main simulation completed.")
