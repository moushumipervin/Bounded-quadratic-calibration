# Appendix: sensitivity to prespecified calibration bounds.
# Run from the repository root after sourcing config, population, and methods.

required_objects <- c("gammas", "bound_grid", "main_n", "main_B")
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects)) {
  stop("Missing required objects: ", paste(missing_objects, collapse = ", "))
}
if (!exists("run_design", mode = "function", inherits = TRUE)) {
  stop("run_design() not found. Source R/calibration_function_revised.R first.")
}

main_results_file <- "results/all_results_l2_calibration_MS.rds"
if (!file.exists(main_results_file)) {
  stop("Main results not found. Run the main simulation first.")
}
main_results <- readRDS(main_results_file)

sens_results <- lapply(bound_grid, function(bd) {
  if (isTRUE(all.equal(as.numeric(bd), c(0.5, 2.5)))) {
    return(main_results)
  }

  r <- lapply(gammas, function(g) {
    run_design(
      g,
      n = main_n,
      lo = bd[1],
      up = bd[2],
      B = main_B,
      time_R = 0
    )
  })
  names(r) <- paste0("gamma=", gammas)
  r
})

names(sens_results) <- vapply(
  bound_grid,
  function(bd) sprintf("[%.1f, %.1f]", bd[1], bd[2]),
  character(1)
)

dir.create("results", showWarnings = FALSE, recursive = TRUE)
saveRDS(sens_results, "results/bound_sensitivity_results.rds")

# Call the table function. Its exact return/write behavior must be checked
# against the original function definition.
sens_table_tex(sens_results)

message("Bound sensitivity analysis completed.")
