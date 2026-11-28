# Generate Tables 7.5--7.6 from the main simulation.
# Run from the repository root after the main simulation.

results_file <- "results/all_results_l2_calibration_MS.rds"
if (!file.exists(results_file)) {
  stop("Main results not found. Run scripts/01_run_main_simulation.R first.")
}
results <- readRDS(results_file)

# Table 7.5: Computational time
tm <- time_table_main(results)
print(tm, row.names = FALSE)
to_latex_rows(tm)
time_table_tex(results, "results/table7_5_computational_time.tex")

# Table 7.6: Computational checks
tc <- time_table_checks(results)
print(tc, digits = 3, row.names = FALSE)
time_checks_tex(results, "results/table7_6_computational_checks.tex")

# Save environment information for the appendix
dir.create("appendix", showWarnings = FALSE, recursive = TRUE)
if (exists("env_info", mode = "function", inherits = TRUE)) {
  capture.output(
    str(env_info()),
    file = "appendix/computational_environment_R_output.txt"
  )
} else {
  warning("env_info() is not defined in the sourced project code.")
}

message("Tables 7.5--7.6 generated.")
