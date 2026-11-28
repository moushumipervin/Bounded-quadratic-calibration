# Finite-population generation
#
# Source this file once, before running run_design().
# Do not add rm(list = ls()) here: it would erase objects already loaded
# into the current R session.

cal_residual <- function(X, b, w) {
  max(abs(as.vector(crossprod(X, w)) - b)) /
    (nrow(X) + max(abs(b)))
}

set.seed(1)

N <- 5000

# Generate population covariates
z1 <- runif(N, -2, 2)
z2 <- runif(N, -2, 2)
z3 <- rnorm(N)
z4 <- as.vector(scale(exp(rnorm(N, 0, 1.2))))

Xraw <- cbind(
  z1, z2, z3, z4,
  z1^2, z2^2, z1*z2, z3*z4, z1*z4
)

# Generate population outcomes
lin <- 1 + as.vector(
  cbind(z1, z2, z3, z4) %*% c(1, -0.5, 0.35, 0.25)
)

Y_pop <- cbind(
  Linear = lin + 0.5*rnorm(N),
  Nonlinear = lin +
    0.5*(z4^2 - mean(z4^2)) +
    0.4*(z2*z3) +
    0.3*(z1*z2*z4) +
    0.5*rnorm(N)
)

# Population truths
truth <- colMeans(Y_pop)
ynames <- colnames(Y_pop)

# Linear predictor used by the sampling/design mechanism
eta0 <- as.vector(
  cbind(z1, z2, z3, z4) %*% c(-0.6, 0.4, 0, 0.4)
)

# Calibration variables and known population totals
X_pop <- cbind(1, scale(Xraw))
b <- colSums(X_pop)
p <- ncol(X_pop)
