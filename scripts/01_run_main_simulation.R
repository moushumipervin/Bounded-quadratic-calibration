# Main simulation
# Run from the repository root after sourcing config, population, and methods.

required_objects <- c(
  "gammas", "main_n", "main_lo", "main_up", "main_B",
  "main_time_R", "main_time_reps", "X_pop", "Y_pop",
  "truth", "eta0", "b", "p"
)
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects)) {
  stop(
    "Missing required objects: ", paste(missing_objects, collapse = ", "),
    ". Source R/config.R and R/generate_population.R first."
  )
}
if (!exists("run_design", mode = "function", inherits = TRUE)) {
  stop("run_design() not found. Source R/calibration_function_revised.R first.")
}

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
