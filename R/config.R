# Project configuration


GAMMA_GRID <- c(0, 0.5, 1)     # was c(0, 0.5, 1.5)
CAL_TOL    <- 1e-8             # use the value that produced the reported tables
MAX_ITER   <- 100              # likewise
BOUND_TOL  <- 1e-10            # tolerance for checking L*d <= w <= U*d

if (is.null(gammas) || length(gammas) == 0L) {
  stop("Set gammas in R/config.R to the exact values used in the study.")
}

# Main simulation settings from the supplied driver
main_n <- 500
main_lo <- 0.5
main_up <- 2.5
main_B <- 1000
main_time_R <- 50
main_time_reps <- 20

# Prespecified sensitivity bounds from the supplied driver
bound_grid <- list(
  c(0.2, 5),
  c(0.3, 3),
  c(0.5, 2.5),
  c(0.7, 1.5)
)
