# Generate Tables 7.1--7.4 from the main simulation.
# Run from the repository root after the main simulation.

results_file <- "results/all_results_l2_calibration_MS.rds"
if (!file.exists(results_file)) {
  stop("Main results not found. Run scripts/01_run_main_simulation.R first.")
}
results <- readRDS(results_file)

# Table 7.1: RMSE and confidence intervals
rt <- rmse_ci_table(results)
rmse_table_tex(rt, "results/table7_1_rmse.tex")

# Table 7.2: Bias
bt <- bias_table_paper(results, y = "Nonlinear")
print(bt, digits = 3, row.names = FALSE)
bias_table_tex(bt, "results/table7_2_bias.tex")

# Table 7.3: Effective sample size
ess_table_tex(results, "results/table7_3_ess.tex")

# Table 7.4: Weight-bound diagnostics
bounds_table_tex(results, "results/table7_4_bounds.tex")

message("Tables 7.1--7.4 generated.")
