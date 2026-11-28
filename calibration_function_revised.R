# STEP 2: UNRESTRICTED ordinary L2 (GREG)
fit_l2 <- function(X,b,d) {
  q <- 1/d
  G <- crossprod(X, sweep(X,1,q,"/"))
  a <- as.vector(solve(G, b-as.vector(crossprod(X,d))))
  d + as.vector(X%*%a)/q
}

# STEP 3: BOUNDED Huberized L2 (your original safeguarded dual Newton)
huber_newton_q <- function(
    X, b, d, q, L, U,
    tol = CAL_TOL, maxit = MAX_ITER) {
  n <- nrow(X); p <- ncol(X)
  #stopifnot(all(q>0),all(L<d),all(d<U))
  h0 <- as.vector((b-crossprod(X,d))/n)
  clipJ <- function(t) pmin(U-d,pmax(L-d,t))
  ellB <- function(lambda) {
    t <- as.vector(X%*%lambda)/(n*q)
    ct <- clipJ(t)
    sum(lambda*h0)-.5*sum(q*(t^2-(t-ct)^2))
  }
  G <- crossprod(X,sweep(X,1,q,"/"))
  lambda <- tryCatch(n*as.vector(solve(G,b-crossprod(X,d))),
                     error=function(e) rep(0,p))
  scale <- mean(diag(G))/n^2
  for(it in 0:maxit) {
    t <- as.vector(X%*%lambda)/(n*q)
    w <- d+clipJ(t)
    grad <- as.vector((b-crossprod(X,w))/n)
    rel <- max(abs(grad))/(1+max(abs(b/n)))
    #rel <-  max(abs(b - crossprod(X, w)))
    if(!is.finite(rel)) stop("Newton: nonfinite residual")
    #if(rel<tol) return(w)
    if(rel < tol) {
      attr(w, "iterations") <- it
      return(w)
    }
    if(it==maxit) break
    free <- (t>L-d)&(t<U-d)
    XF <- X[free,,drop=FALSE]
    H <- crossprod(XF,sweep(XF,1,q[free],"/"))/n^2
    tau <- max(scale*min(1,sqrt(sum(grad^2))),1e-12*scale)
    direction <- tryCatch(as.vector(solve(H+tau*diag(p),grad)),
                          error=function(e) NULL)
    if(is.null(direction)) stop("Newton: Hessian solve failed")
    step <- 1; f0 <- ellB(lambda); slope <- sum(grad*direction)
    accepted <- FALSE
    for(j in seq_len(50)) {
      cand <- lambda+step*direction
      f1 <- ellB(cand)
      if(is.finite(f1) &&
         (f1>=f0+1e-4*step*slope ||
          abs(f1-f0)<=1e-12*(1+abs(f0)))) {
        accepted <- TRUE
        break
      }
      step <- step/2
    }
    if(!accepted) stop("Newton: line search failed")
    lambda <- cand
  }
  stop("Newton: not_converged")
}

# STEP 4: UNRESTRICTED design-weighted PEL and ET
# min sum_i d_i*phi(g_i) subject to X' diag(d) g = b and g > 0.
# PEL: phi(g) = -log(g) + g - 1,  g = 1/(1 - X*theta)
# ET:  phi(g) = g*log(g) - g + 1, g = exp(X*theta)
# No clipping and no finite bound on g is imposed for these methods.
fit_entropy_unbounded <- function(X, b, d, type=c("PEL", "ET"),
                                  tol=CAL_TOL, maxit=MAX_ITER) {
  type <- match.arg(type)
  p <- ncol(X)
  stopifnot(all(d > 0), nrow(X) == length(d), length(b) == p)
  
  # Scaling ONLY improves numerical conditioning; it does not change weights.
  scales <- rep(1, p)
  if (p > 1) {
    scales[-1] <- apply(X[, -1, drop=FALSE], 2, sd)
  }
  scales[!is.finite(scales) | scales < 1e-8] <- 1
  A <- sweep(X, 2, scales, "/")
  bs <- as.vector(b/scales)
  
  evaluate <- function(theta) {
    eta <- as.vector(A %*% theta)
    if (type == "ET") {
      # Avoid overflow and numerical underflow, rather than imposing a bound.
      if (any(!is.finite(eta)) || any(eta > 700) || any(eta < -700))
        return(NULL)
      g <- exp(eta)
      dg <- g
      conjugate <- expm1(eta) # phi*(eta) = exp(eta) - 1
    } else {
      if (any(!is.finite(eta)) || any(eta >= 1)) return(NULL)
      g <- 1/(1-eta)
      dg <- g^2
      conjugate <- -log1p(-eta) # phi*(eta) = -log(1-eta)
    }
    if (any(!is.finite(g)) || any(g <= 0)) return(NULL)
    
    # Minimize convex negative dual
    value <- sum(d*conjugate) - sum(theta*bs)
    grad <- as.vector(crossprod(A, d*g) - bs)
    if (!is.finite(value) || any(!is.finite(grad))) return(NULL)
    list(value=value, grad=grad, g=g, dg=dg)
  }
  
  theta <- rep(0, p)
  for (it in 0:maxit) {
    cur <- evaluate(theta)
    if (is.null(cur)) stop(type, ": invalid dual iterate")
    #relative_resid <- max(abs(cur$grad))/(1+max(abs(bs)))
    #if (relative_resid < tol) return(as.vector(d*cur$g))
    w <- as.vector(d * cur$g)
    relative_resid <- cal_residual(X, b, w)
    
    if (relative_resid < tol) return(w)
    if (it == maxit) break
    
    H <- crossprod(A, sweep(A, 1, d*cur$dg, "*"))
    step_direction <- tryCatch(as.vector(solve(H, -cur$grad)),
                               error=function(e) NULL)
    if (is.null(step_direction) || any(!is.finite(step_direction))) {
      ridge <- 1e-8 * max(1, mean(diag(H)))
      step_direction <- tryCatch(
        as.vector(solve(H + diag(ridge,p), -cur$grad)),
        error=function(e) NULL)
    }
    if (is.null(step_direction) || any(!is.finite(step_direction)))
      stop(type, ": linear solve failed")
    
    slope <- sum(cur$grad*step_direction)
    if (!is.finite(slope) || slope >= 0)
      stop(type, ": no descent direction")
    
    accepted <- FALSE
    step <- 1
    for (j in seq_len(65)) {
      nxt <- evaluate(theta + step*step_direction)
      if (!is.null(nxt) &&
          nxt$value <= cur$value + 1e-4*step*slope) {
        accepted <- TRUE
        break
      }
      step <- step/2
    }
    if (!accepted) stop(type, ": line search failed")
    theta <- theta + step*step_direction
  }
  stop(type, ": not_converged")
}
# Entropy tilting with the SAME box: w = d*clip(exp(X theta), lo, up), exact calibration
fit_et_box <- function(X, b, d, lo, up, tol = CAL_TOL, maxit = MAX_ITER) {
  p <- ncol(X); sc <- c(1, apply(X[, -1, drop = FALSE], 2, sd))
  A <- sweep(X, 2, sc, "/"); bs <- b/sc; a0 <- log(lo); c0 <- log(up)
  Phi <- function(s) ifelse(s < a0, lo*(s - a0) + lo,
                            ifelse(s <= c0, exp(s), up*(s - c0) + up))
  ev <- function(th) {
    eta <- as.vector(A %*% th); if (any(!is.finite(eta))) return(NULL)
    g <- pmin(up, pmax(lo, exp(pmin(eta, 50))))
    list(val = sum(d*Phi(eta)) - sum(th*bs), grad = as.vector(crossprod(A, d*g)) - bs,
         free = (eta > a0) & (eta < c0), eta = eta, g = g)
  }
  th <- rep(0, p)
  for (it in 0:maxit) {
    cur <- ev(th); if (is.null(cur)) stop("ETbox: invalid iterate")
    #if (max(abs(cur$grad))/(1 + max(abs(bs))) < tol) return(d*cur$g)
    w <- as.vector(d * cur$g)
    relative_resid <- cal_residual(X, b, w)
    
    if (relative_resid < tol) return(w)
    
    if (it == maxit) break
    AF <- A[cur$free, , drop = FALSE]
    H  <- crossprod(AF, AF*(d[cur$free]*exp(cur$eta[cur$free])))
    H  <- H + diag(1e-10*max(1, mean(diag(H))), p)
    dir <- tryCatch(as.vector(solve(H, -cur$grad)), error = function(e) NULL)
    if (is.null(dir) || any(!is.finite(dir))) stop("ETbox: solve failed")
    slope <- sum(cur$grad*dir); step <- 1; ok <- FALSE
    for (j in 1:60) {
      nx <- ev(th + step*dir)
      if (!is.null(nx) && nx$val <= cur$val + 1e-4*step*slope) { ok <- TRUE; break }
      step <- step/2
    }
    if (!ok) stop("ETbox: line search failed")
    th <- th + step*dir
  }
  stop("ETbox: not_converged")
}

# Deville-Sarndal logit range-restricted calibration: g = w/d in (lo, up)
fit_logit_box <- function(X, b, d, lo, up, tol = CAL_TOL, maxit = MAX_ITER) {
  p <- ncol(X); sc <- c(1, apply(X[, -1, drop = FALSE], 2, sd))
  A <- sweep(X, 2, sc, "/"); bs <- b/sc
  Ak <- (up - lo)/((1 - lo)*(up - 1))
  lad <- function(a, bb) pmax(a, bb) + log1p(exp(-abs(a - bb)))
  Fv  <- function(u) lo*u + (up - lo)/Ak * lad(log(up - 1), log(1 - lo) + Ak*u)
  gf  <- function(u) lo + (up - lo)*(1 - lo)/((up - 1)*exp(pmin(-Ak*u, 700)) + (1 - lo))
  ev  <- function(th) { u <- as.vector(A %*% th); if (any(!is.finite(u))) return(NULL)
  g <- gf(u); list(val = sum(d*Fv(u)) - sum(th*bs), grad = as.vector(crossprod(A, d*g)) - bs,
                   g = g, dg = Ak*(g - lo)*(up - g)/(up - lo)) }
  th <- rep(0, p)
  for (it in 0:maxit) {
    cur <- ev(th); if (is.null(cur)) stop("Logit: invalid iterate")
    if (max(abs(cur$grad))/(1 + max(abs(bs))) < tol) return(d*cur$g)
    if (it == maxit) break
    H <- crossprod(A, A*(d*cur$dg)) + diag(1e-10, p)
    dir <- tryCatch(as.vector(solve(H, -cur$grad)), error = function(e) NULL)
    if (is.null(dir) || any(!is.finite(dir))) stop("Logit: solve failed")
    slope <- sum(cur$grad*dir); step <- 1; ok <- FALSE
    for (j in 1:60) { nx <- ev(th + step*dir)
    if (!is.null(nx) && nx$val <= cur$val + 1e-4*step*slope) { ok <- TRUE; break }
    step <- step/2 }
    if (!ok) stop("Logit: line search failed")
    th <- th + step*dir
  }
  stop("Logit: not_converged")
}
# =====================================================
# KIM'S REDUCED-FACTOR IRLS
# Weighted bounded L2 calibration
# =====================================================

irls_monograph <- function(
    X, b, d, q, L, U,
    tol_lambda = 1e-12,
    tol_cal = CAL_TOL,
    maxit = MAX_ITER) {
  
  n <- nrow(X)
  p <- ncol(X)
  
  h <- as.vector(b - crossprod(X, d))
  
  # Step 0: Start from unrestricted GREG
  G <- crossprod(X, sweep(X, 1, q, "/"))
  
  lambda <- tryCatch(
    as.vector(solve(G, h)),
    error = function(e) NULL
  )
  
  if (is.null(lambda)) {
    return(list(
      status = "initial_solve_failed",
      converged = FALSE
    ))
  }
  
  lower_adj <- L - d
  upper_adj <- U - d
  
  for (it in seq_len(maxit)) {
    
    # Step 1: Tentative linear adjustments
    t <- as.vector(X %*% lambda) / q
    
    # Step 2: Clip and construct factors
    ct <- pmin(upper_adj, pmax(lower_adj, t))
    
    u <- rep(1, n)
    nz <- (t != 0)
    u[nz] <- ct[nz] / t[nz]
    
    # Step 3: Reweighted calibration matrix
    A <- crossprod(
      X,
      sweep(X, 1, u/q, "*")
    )
    
    lambda_new <- tryCatch(
      as.vector(solve(A, h)),
      error = function(e) NULL
    )
    
    if (is.null(lambda_new) ||
        any(!is.finite(lambda_new))) {
      
      return(list(
        status = "linear_solve_failed",
        converged = FALSE,
        iterations = it
      ))
    }
    
    # Step 4: Monograph stopping criterion
    lambda_change <- max(abs(lambda_new - lambda))
    lambda <- lambda_new
    
    t_final <- as.vector(X %*% lambda) / q
    
    ct_final <- pmin(
      upper_adj,
      pmax(lower_adj, t_final)
    )
    
    w_final <- d + ct_final
    
    cal_error <- max(abs(crossprod(X, w_final) - b))
    
    rel_cal_error <- cal_error /
      (n + max(abs(b)))
    
    if (is.finite(rel_cal_error) && rel_cal_error < tol_cal) {
      return(list(
        status = "ok",
        converged = TRUE,
        w = w_final,
        lambda = lambda,
        iterations = it,
        lambda_change = lambda_change,
        calibration_error = cal_error,
        relative_calibration_error = rel_cal_error
      ))
    }
  }
  
  list(
    status = "not_converged",
    converged = FALSE,
    iterations = maxit
  )
}


irls_huber_q <- function(
    X, b, d, q, L, U,
    tol = CAL_TOL,
    maxit = MAX_ITER) {
  
  n <- nrow(X)
  p <- ncol(X)
  
  h <- as.vector(b - crossprod(X, d))
  
  # Same unrestricted starting multiplier as Newton
  G <- crossprod(X, sweep(X, 1, q, "/"))
  
  lambda <- tryCatch(
    n * as.vector(solve(G, h)),
    error = function(e) rep(0, p)
  )
  
  lower_adj <- L - d
  upper_adj <- U - d
  
  for (it in 0:maxit) {
    
    # Proposed adjustment
    t <- as.vector(X %*% lambda) / (n*q)
    
    # Clipped adjustment
    ct <- pmin(upper_adj, pmax(lower_adj, t))
    
    # Calibrated weights
    w <- d + ct
    
    # Calibration residual
    g <- as.vector((b - crossprod(X, w)) / n)
    #relative_resid <- max(abs(b - crossprod(X, w)))
    relative_resid <- max(abs(g)) /(1 + max(abs(b / n)))
    #relative_resid <- max(abs(g)) /(1 + max(abs(b / n)))
    if (!is.finite(relative_resid)) {
      return(list(
        status = "numerical_failure",
        converged = FALSE,
        iterations = it
      ))
    }
    
    if (relative_resid < tol) {
      return(list(
        status = "ok",
        converged = TRUE,
        w = w,
        lambda = lambda,
        iterations = it,
        calibration_error =
          max(abs(crossprod(X, w) - b)),
        n_lower = sum(t <= lower_adj),
        n_upper = sum(t >= upper_adj)
      ))
    }
    
    if (it == maxit) break
    
    # =========================================
    # IRLS REDUCED FACTORS
    # =========================================
    
    u <- rep(1, n)
    
    nz <- (t != 0)
    
    u[nz] <- ct[nz] / t[nz]
    
    # =========================================
    # REWEIGHTED CALIBRATION MATRIX
    # =========================================
    
    A <- crossprod(
      X,
      sweep(X, 1, u/q, "*")
    )
    
    lambda_new <- tryCatch(
      n * as.vector(solve(A, h)),
      error = function(e) NULL
    )
    
    if (is.null(lambda_new) ||
        any(!is.finite(lambda_new))) {
      
      return(list(
        status = "linear_solve_failed",
        converged = FALSE,
        iterations = it
      ))
    }
    
    lambda <- lambda_new
  }
  
  list(
    status = "not_converged",
    converged = FALSE,
    iterations = maxit,
    calibration_error =
      max(abs(crossprod(X, w) - b))
  )
}


irls_huber_old <- function(
    X, b, d, L, U,
    tol = CAL_TOL,
    maxit = MAX_ITER) {
  
  n <- nrow(X)
  p <- ncol(X)
  
  # =========================================
  # CALIBRATION DISCREPANCY
  # =========================================
  
  h <- as.vector(b - crossprod(X, d))
  
  # =========================================
  # INITIAL UNRESTRICTED MULTIPLIER
  # =========================================
  
  G <- crossprod(
    X,
    sweep(X, 1, d, "*")
  )
  
  lambda <- tryCatch(
    as.vector(solve(G, h)),
    error = function(e) rep(0, p)
  )
  
  # =========================================
  # RELATIVE WEIGHT BOUNDS
  # =========================================
  
  lower_adj <- (L - 1) * d
  upper_adj <- (U - 1) * d
  
  # =========================================
  # REDUCED-FACTOR IRLS ITERATION
  # =========================================
  
  for (it in 0:maxit) {
    
    # Unrestricted quadratic adjustment
    t <- d * as.vector(X %*% lambda)
    
    # Clipped adjustment
    ct <- pmin(upper_adj, pmax(lower_adj, t))
    
    # Bounded calibration weights
    w <- d + ct
    
    # =========================================
    # CALIBRATION RESIDUAL
    # =========================================
    
    g <- as.vector(
      (b - crossprod(X, w)) / n
    )
    
    relative_resid <- max(abs(g)) /
      (1 + max(abs(b / n)))
    
    if (!is.finite(relative_resid)) {
      return(list(
        status = "numerical_failure",
        converged = FALSE,
        iterations = it
      ))
    }
    
    if (relative_resid < tol) {
      return(list(
        status = "ok",
        converged = TRUE,
        w = w,
        lambda = lambda,
        iterations = it,
        calibration_error =
          max(abs(crossprod(X, w) - b)),
        relative_error = relative_resid,
        n_lower = sum(t <= lower_adj),
        n_upper = sum(t >= upper_adj)
      ))
    }
    
    if (it == maxit) break
    
    # =========================================
    # REDUCED FACTORS
    # =========================================
    
    v <- rep(1, n)
    
    nz <- (t != 0)
    
    v[nz] <- ct[nz] / t[nz]
    
    # =========================================
    # REWEIGHTED CALIBRATION MATRIX
    # A = X' V D X
    # =========================================
    
    A <- crossprod(
      X,
      sweep(X, 1, v * d, "*")
    )
    
    # =========================================
    # UPDATE LAGRANGE MULTIPLIER
    # =========================================
    
    lambda_new <- tryCatch(
      as.vector(solve(A, h)),
      error = function(e) NULL
    )
    
    if (is.null(lambda_new) ||
        any(!is.finite(lambda_new))) {
      
      return(list(
        status = "linear_solve_failed",
        converged = FALSE,
        iterations = it,
        calibration_error =
          max(abs(crossprod(X, w) - b))
      ))
    }
    
    lambda <- lambda_new
  }
  
  # =========================================
  # MAXIMUM ITERATIONS REACHED
  # =========================================
  
  list(
    status = "not_converged",
    converged = FALSE,
    w = w,
    lambda = lambda,
    iterations = maxit,
    calibration_error =
      max(abs(crossprod(X, w) - b)),
    relative_error = relative_resid,
    n_lower = sum(t <= lower_adj),
    n_upper = sum(t >= upper_adj)
  )
}



fit_survey_cal <- function(X, b, d,
                           method = "linear",
                           bounds ) {
  
  vars <- paste0("x", seq_len(ncol(X) - 1))
  
  dat <- as.data.frame(X[, -1, drop = FALSE])
  names(dat) <- vars
  dat$base_weight <- d
  
  des <- survey::svydesign(
    ids = ~1,
    weights = ~base_weight,
    data = dat
  )
  
  f <- stats::reformulate(vars)
  
  pop_totals <- setNames(
    as.numeric(b),
    c("(Intercept)", vars)
  )
  
  fit <- survey::calibrate(
    design = des,
    formula = f,
    population = pop_totals,
    calfun = method,
    bounds = bounds,
    epsilon = CAL_TOL,
    maxit = MAX_ITER,
    force = FALSE
  )
  
  w <- as.numeric(weights(fit))
  
  # Verify exact calibration
  err <- cal_residual(X, b, w)
  
  if (!is.finite(err) || err >= CAL_TOL) {
    stop("Survey calibration error exceeds tolerance")
  }
  # Verify bounds
  if (any(w / d < bounds[1] - 1e-8 |
          w / d > bounds[2] + 1e-8)) {
    stop("Survey weights violate bounds")
  }
  
  w
}

# ADDITIONAL BOUNDED-L2 SOLVERS (same objective as Huber and IRLS)
# Dependencies: lpSolve, quadprog, sampling, osqp, Matrix
# These solvers are run on the same sampled units and same box.
phase1_start <- function(X, b, L, U) {
  
  n <- nrow(X)
  p <- ncol(X)
  
  width <- U - L
  
  # Represent w = L + z.
  # Variables are (z_1,...,z_n, eta).
  #
  # X' z = b - X' L
  # z_i >= eta * width_i
  # z_i <= (1-eta) * width_i
  
  Aeq <- cbind(t(X), rep(0, p))
  Alo <- cbind(-diag(n), width)
  Ahi <- cbind(diag(n), width)
  
  A <- rbind(Aeq, Alo, Ahi)
  
  rhs <- c(
    b - as.vector(crossprod(X, L)),
    rep(0, n),
    width
  )
  
  dirs <- c(
    rep("=", p),
    rep("<=", 2 * n)
  )
  
  objective <- c(rep(0, n), 1)
  
  fit <- lpSolve::lp(
    direction = "max",
    objective.in = objective,
    const.mat = A,
    const.dir = dirs,
    const.rhs = rhs
  )
  
  if (fit$status == 2) {
    return(list(status = "infeasible"))
  }
  
  if (fit$status != 0) {
    return(list(status = "LP_failure"))
  }
  
  eta <- fit$solution[n + 1]
  
  if (eta <= 1e-8) {
    return(list(status = "no_strict_interior"))
  }
  
  w0 <- L + fit$solution[seq_len(n)]
  
  cal_error <- max(abs(
    as.vector(crossprod(X, w0)) - b
  ))
  
  if (cal_error > 1e-5 ||
      any(w0 < L - 1e-7) ||
      any(w0 > U + 1e-7)) {
    
    return(list(status = "phase1_check_failed"))
  }
  
  list(status = "ok", w = w0)
}


# =====================================================
# 3. KIM-STYLE PRIMAL ACTIVE-SET ALGORITHM
#    WITH TWO-SIDED BOUNDS
# =====================================================

box_active_set <- function(
    X, b, d, q, L, U,
    tol = CAL_TOL,
    maxit = MAX_ITER) {
  
  n <- nrow(X)
  p <- ncol(X)
  
  # STEP 1: Feasible starting weights
  initial <- phase1_start(X, b, L, U)
  
  if (initial$status != "ok") {
    return(list(status = initial$status))
  }
  
  w <- initial$w
  
  # Initialize lower/upper active sets
  AL <- which(abs(w - L) < 1e-8)
  AU <- which(abs(w - U) < 1e-8)
  
  for (k in seq_len(maxit)) {
    
    # STEP 2: Current free set
    F <- setdiff(seq_len(n), c(AL, AU))
    
    XF <- X[F, , drop = FALSE]
    
    if (qr(XF)$rank < p) {
      return(list(status = "rank_failure"))
    }
    
    # STEP 3: Fix active weights
    fixed <- numeric(n)
    
    fixed[AL] <- L[AL]
    fixed[AU] <- U[AU]
    
    # STEP 4: Kim's weighted free-set equations
    #
    # lambda = (XF' QF^-1 XF)^-1 *
    #          (b - XF' dF - XAL' L - XAU' U)
    
    rhs <- b -
      as.vector(crossprod(X, fixed)) -
      as.vector(crossprod(XF, d[F]))
    
    gram <- crossprod(
      XF,
      sweep(XF, 1, q[F], "/")
    )
    
    lambda <- as.vector(solve(gram, rhs))
    
    # Candidate weights
    w_tilde <- fixed
    
    w_tilde[F] <- d[F] +
      as.vector(XF %*% lambda) / q[F]
    
    # STEP 5: Search direction
    direction <- w_tilde - w
    
    # STEP 6: Check current free-set optimum
    if (max(abs(direction)) <= tol) {
      
      # KKT multipliers at lower-active units
      muL <- q[AL] * (L[AL] - d[AL]) -
        as.vector(
          X[AL, , drop = FALSE] %*% lambda
        )
      
      # KKT multipliers at upper-active units
      muU <- as.vector(
        X[AU, , drop = FALSE] %*% lambda
      ) - q[AU] * (U[AU] - d[AU])
      
      # KKT termination condition
      if (all(muL >= -tol) &&
          all(muU >= -tol)) {
        
        cal_error <- max(abs(
          as.vector(crossprod(X, w)) - b
        ))
        
        bound_error <- max(c(
          L - w,
          w - U,
          0
        ))
        
        if (cal_error > 1e-5 ||
            bound_error > 1e-6) {
          return(list(status = "validation_failure"))
        }
        
        return(list(
          status = "ok",
          w = w,
          iterations = k,
          n_lower = length(AL),
          n_upper = length(AU)
        ))
      }
      
      # Release constraint with most negative
      # KKT multiplier
      worstL <- if (length(muL)) min(muL) else Inf
      worstU <- if (length(muU)) min(muU) else Inf
      
      if (worstL <= worstU) {
        AL <- AL[-which.min(muL)]
      } else {
        AU <- AU[-which.min(muU)]
      }
      
      next
    }
    
    # STEP 7: Maximum feasible step length
    decreasing <- F[direction[F] < 0]
    increasing <- F[direction[F] > 0]
    
    steps <- c(
      (L[decreasing] - w[decreasing]) /
        direction[decreasing],
      (U[increasing] - w[increasing]) /
        direction[increasing]
    )
    
    blockers <- c(decreasing, increasing)
    
    alpha_max <- if (length(steps)) {
      min(steps)
    } else {
      Inf
    }
    
    alpha <- min(1, alpha_max)
    
    if (alpha <= 1e-12) {
      return(list(status = "degenerate_step"))
    }
    
    # STEP 8: Update weights
    w <- w + alpha * direction
    
    # STEP 9: Add blocking constraint
    if (alpha < 1 - 1e-12) {
      
      j <- blockers[which.min(steps)]
      
      if (direction[j] < 0) {
        w[j] <- L[j]
        AL <- c(AL, j)
      } else {
        w[j] <- U[j]
        AU <- c(AU, j)
      }
    }
  }
  
  list(status = "max_iterations")
}

direct_primal_QP <- function(X, b, d, q, L, U) {
  
  n <- nrow(X)
  p <- ncol(X)
  
  fit <- quadprog::solve.QP(
    Dmat = diag(q),
    dvec = q * d,
    
    Amat = cbind(
      X,
      diag(n),
      -diag(n)
    ),
    
    bvec = c(
      b,
      L,
      -U
    ),
    
    meq = p
  )
  
  fit$solution
}



# Comparison package solvers.
solve_sampling <- function(X, b, d, q, L, U) {
  # The package prints non-convergence using cat(), NOT warning().
  # capture.output() prevents repeated console output and makes it
  # possible to distinguish a returned vector from a converged fit.
  g <- NULL
  printed <- utils::capture.output({
    g <- sampling::calib(
      Xs = X, d = d, total = as.numeric(b),
      q = 1 / (d*q), method = "truncated",
      bounds = c(low = LOWER_RATIO, upp = UPPER_RATIO),
      max_iter = 1000
    )
  }, type = "output")
  
  if (any(grepl("no convergence", printed, ignore.case = TRUE))) {
    stop("sampling::calib reported NONCONVERGENCE at 1000 iterations")
  }
  if (is.null(g) || length(g) != length(d) || any(!is.finite(g))) {
    stop("sampling::calib returned invalid weights")
  }
  d * as.numeric(g)
}

solve_osqp <- function(X, b, d, q, L, U) {
  n <- length(d)
  # w is the optimization variable. Use sparse quadratic constraints.
  A <- rbind(Matrix::Matrix(t(X), sparse = TRUE), Matrix::Diagonal(n))
  fit <- osqp::solve_osqp(
    P = Matrix::Diagonal(n, x = q), q = -q*d,
    A = A, l = c(b, L), u = c(b, U),
    pars = osqp::osqpSettings(
      verbose = FALSE, eps_abs = 1e-8, eps_rel = 1e-8,
      max_iter = 20000L, polishing = TRUE
    )
  )
  if (is.null(fit$x)) stop("OSQP returned no weights")
  if (!grepl("^solved", tolower(as.character(fit$info$status)))) {
    stop(paste("OSQP status:", fit$info$status))
  }
  as.numeric(fit$x)
}
check_feasibility <- function(X, b, L, U) {
  
  n <- nrow(X)
  p <- ncol(X)
  
  # Express w = L + z, with 0 <= z <= U-L
  A <- rbind(
    t(X),
    diag(n)
  )
  
  rhs <- c(
    as.vector(b - crossprod(X, L)),
    U - L
  )
  
  dirs <- c(
    rep("=", p),
    rep("<=", n)
  )
  
  fit <- lpSolve::lp(
    direction = "min",
    objective.in = rep(0, n),
    const.mat = A,
    const.dir = dirs,
    const.rhs = rhs
  )
  
  if (fit$status == 0) {
    w <- L + fit$solution
    
    err <- max(abs(crossprod(X, w) - b))
    
    if (err <= 1e-5) {
      return("feasible")
    }
    
    return("numerical_uncertain")
  }
  
  if (fit$status == 2) {
    return("infeasible")
  }
  
  return("LP_failure")
}

solve_primal <- function(X,b,d,q,L,U) {
  fit <- box_active_set(X,b,d,q,L,U)
  if (!identical(fit$status,"ok")) stop(fit$status)
  fit$w
}
run_design <- function(gamma, n, lo, up, B = 500, seed0 = 5000,
                       time_R = 50, time_reps = 20) {

  pi_pop  <- make_pi(gamma, n)
  bounded <- c("ET_box", "Huber", "Linear", "IRLS", "IRLS_Monograph",
               "Primal_AS", "Direct_QP", "OSQP")
  same_qp <- c("Huber", "Linear", "IRLS", "IRLS_Monograph",
               "Primal_AS", "Direct_QP", "OSQP")
  na_y <- setNames(rep(NA_real_, length(ynames)), ynames)
  out  <- vector("list", B * 20); k <- 0L

  # repeated high-resolution timing: c(median ms, IQR ms)
  timeit <- function(f) {
    tt <- as.numeric(bench::mark(f(), iterations = time_reps, check = FALSE,
                                 filter_gc = FALSE, memory = FALSE)$time[[1]])
    1000 * c(median(tt), IQR(tt))
  }

  for (r in 1:B) {
    set.seed(seed0 + r)
    S <- which(rbinom(N, 1, pi_pop) == 1)
    X <- X_pop[S, , drop = FALSE]; d <- 1 / pi_pop[S]; Y <- Y_pop[S, , drop = FALSE]
    lower <- lo * d; upper <- up * d; q <- 1 / d
    ns <- length(d); p <- ncol(X)
    do_time <- (r <= time_R) && (time_reps > 0)

    ## ---- solvers (iteration counts attached where available) ----
    sol <- list(
      HT     = function() d,
      GREG   = function() fit_l2(X, b, d),
      ET     = function() fit_entropy_unbounded(X, b, d, "ET"),
      PEL    = function() fit_entropy_unbounded(X, b, d, "PEL"),
      NonNeg = function() huber_newton_q(X, b, d, q, 1e-3 * d, rep(Inf, ns)),
      ET_box = function() fit_et_box(X, b, d, lo, up),
      Huber  = function() huber_newton_q(X, b, d, q, lower, upper),
      Linear = function() fit_survey_cal(X, b, d, method = "linear", bounds = c(lo, up)),
      IRLS = function() {
        f <- irls_huber_q(X, b, d, q, lower, upper)
        if (is.null(f$w)) stop(f$status)
        structure(f$w, iterations = f$iterations)
      },
      IRLS_Monograph = function() {
        f <- irls_monograph(X, b, d, q, lower, upper)
        if (is.null(f$w)) stop(f$status)
        structure(f$w, iterations = f$iterations)
      },
      Primal_AS = function() {
        f <- box_active_set(X, b, d, q, lower, upper)
        if (!identical(f$status, "ok")) stop(f$status)
        structure(f$w, iterations = f$iterations)
      },
      Direct_QP = function() {
        f <- quadprog::solve.QP(Dmat = diag(q), dvec = q * d,
                                Amat = cbind(X, diag(ns), -diag(ns)),
                                bvec = c(b, lower, -upper), meq = p)
        structure(f$solution, iterations = f$iterations[1])
      },
      OSQP = function() {
        A <- rbind(Matrix::Matrix(t(X), sparse = TRUE), Matrix::Diagonal(ns))
        f <- osqp::solve_osqp(
          P = Matrix::Diagonal(ns, x = q), q = -q * d, A = A,
          l = c(b, lower), u = c(b, upper),
          pars = osqp::osqpSettings(verbose = FALSE, eps_abs = 1e-8, eps_rel = 1e-8,
                                    max_iter = 20000L, polishing = TRUE))
        if (!grepl("^solved", tolower(as.character(f$info$status)))) stop(f$info$status)
        structure(as.numeric(f$x), iterations = f$info$iter)
      })

    ## ---- construction steps alone ("of which" rows) ----
    setups <- list(
      Direct_QP_setup = function() list(diag(q), cbind(X, diag(ns), -diag(ns))),
      OSQP_setup      = function() list(Matrix::Diagonal(ns, x = q),
                                        rbind(Matrix::Matrix(t(X), sparse = TRUE),
                                              Matrix::Diagonal(ns))),
      Linear_setup    = function() {
        dat <- as.data.frame(X[, -1, drop = FALSE]); dat$base_weight <- d
        survey::svydesign(ids = ~1, weights = ~base_weight, data = dat)
      })

    ## ---- reference solution of the bounded QP ----
    w_ref   <- tryCatch(as.numeric(sol$Direct_QP()), error = function(e) NULL)
    obj_ref <- if (!is.null(w_ref)) 0.5 * sum(q * (w_ref - d)^2) else NA

    for (m in names(sol)) {
      t0 <- proc.time()[["elapsed"]]
      w  <- tryCatch(sol[[m]](), error = function(e) NULL)
      elapsed_sec <- proc.time()[["elapsed"]] - t0

      it <- attr(w, "iterations"); it <- if (is.null(it)) NA_real_ else as.numeric(it)
      if (!is.null(w)) w <- as.numeric(w)

      ok    <- !is.null(w) && length(w) == ns && all(is.finite(w))
      bviol <- if (ok) max(c((lower - w) / d, (w - upper) / d, 0)) else NA   # on g = w/d scale
      if (ok) {
        ok <- if (m == "HT") all(w > 0) else
          cal_residual(X, b, w) < CAL_TOL &&
          (m == "GREG" || all(w > 0)) &&
          (!(m %in% bounded) || bviol <= BOUND_TOL)                 # external bound check
      }

      tm  <- if (ok && do_time) timeit(sol[[m]]) else c(NA_real_, NA_real_)
      g   <- if (ok) w / d else NULL
      obj <- if (ok) 0.5 * sum(q * (w - d)^2) else NA
      has_ref <- ok && (m %in% same_qp) && !is.null(w_ref)
      est <- if (ok) colSums(Y * w) / N else na_y

      k <- k + 1L
      out[[k]] <- data.frame(
        rep = r, method = m, ok = ok, time_sec = elapsed_sec,
        med_ms       = tm[1],
        iqr_ms       = tm[2],
        iter         = it,
        cal_resid    = if (ok) cal_residual(X, b, w) else NA,
        bound_viol   = bviol,
        obj_rel_diff = if (has_ref) (obj - obj_ref) / obj_ref else NA,
        max_abs_dw   = if (has_ref) max(abs(w - w_ref)) else NA,
        essn  = if (ok) sum(w)^2 / sum(w^2) / ns else NA,
        maxg  = if (ok) max(g) else NA,
        ming  = if (ok) min(g) else NA,
        neg   = if (ok) mean(w < 0) else NA,
        at_lo = if (ok) mean(g <= lo + 1e-6) else NA,
        at_up = if (ok) mean(g >= up - 1e-6) else NA,
        t(est - truth))
    }

    if (do_time) for (m in names(setups)) {
      tm <- timeit(setups[[m]])
      k  <- k + 1L
      out[[k]] <- data.frame(
        rep = r, method = m, ok = TRUE, time_sec = NA,
        med_ms = tm[1], iqr_ms = tm[2], iter = NA, cal_resid = NA, bound_viol = NA,
        obj_rel_diff = NA, max_abs_dw = NA, essn = NA, maxg = NA, ming = NA,
        neg = NA, at_lo = NA, at_up = NA, t(na_y))
    }
  }
  do.call(rbind, out[seq_len(k)])
}

## ============================================================
## Tables from `results` (list over gamma), like make_tables()
## ============================================================

paper_methods <- c(Huber           = "Huber Newton",
                   ET_box          = "Bounded ET",
                   Linear          = "survey bounded linear",
                   IRLS            = "Reduced-factor IRLS",
                   IRLS_Monograph  = "IRLS (monograph)",
                   Primal_AS       = "Primal active-set",
                   Direct_QP       = "Direct QP (Goldfarb-Idnani)",
                   OSQP            = "OSQP",
                   Direct_QP_setup = "  of which: QP matrix setup",
                   OSQP_setup      = "  of which: OSQP matrix setup",
                   Linear_setup    = "  of which: svydesign setup")

## Main table: median ms [IQR over samples], median per-sample ratio vs Huber,
## success % over ALL B replications
time_table_main <- function(results, ref = "Huber") {
  do.call(rbind, lapply(names(paper_methods), function(m) {
    row <- data.frame(Method = paper_methods[[m]])
    for (nm in names(results)) {
      res <- results[[nm]]
      zs  <- res[res$method == m   & res$ok & !is.na(res$med_ms), c("rep", "med_ms")]
      rr  <- res[res$method == ref & res$ok & !is.na(res$med_ms), c("rep", "med_ms")]
      pr  <- merge(zs, rr, by = "rep", suffixes = c("", "_ref"))
      row[[paste0("ms_", nm)]] <- sprintf("%.2f [%.2f, %.2f]", median(zs$med_ms),
                                          quantile(zs$med_ms, 0.25), quantile(zs$med_ms, 0.75))
      row[[paste0("ratio_", nm)]] <- sprintf("%.2f", median(pr$med_ms / pr$med_ms_ref))
    }
    all_m <- do.call(rbind, lapply(results, function(res) res[res$method == m, ]))
    row$Success_pct <- if (grepl("_setup", m)) NA else round(100 * mean(all_m$ok), 1)
    row
  }))
}

## Appendix table: iterations, repeat variability, external checks (pooled over gamma)
time_table_checks <- function(results) {
  all <- do.call(rbind, results)
  ms  <- names(paper_methods)[!grepl("_setup", names(paper_methods))]
  safe_max <- function(x) if (all(is.na(x))) NA else max(x, na.rm = TRUE)
  do.call(rbind, lapply(ms, function(m) {
    zs <- all[all$method == m & all$ok, ]
    data.frame(Method          = paper_methods[[m]],
               N_ok            = nrow(zs),
               Median_iter     = median(zs$iter, na.rm = TRUE),
               Max_iter        = safe_max(zs$iter),
               Within_rel_IQR  = median(zs$iqr_ms / zs$med_ms, na.rm = TRUE),
               Max_cal_resid   = safe_max(zs$cal_resid),
               Max_bound_viol  = safe_max(zs$bound_viol),
               Max_obj_reldiff = safe_max(abs(zs$obj_rel_diff)),
               Max_abs_dw      = safe_max(zs$max_abs_dw),
               row.names = NULL)
  }))
}

## Print a data frame as LaTeX table rows to paste into the paper
to_latex_rows <- function(df) {
  df[is.na(df)] <- "--"
  cat(paste0(apply(df, 1, paste, collapse = " & "), " \\\\"), sep = "\n")
}


weight_table <- function(res,
                         cmp = c("GREG", "ET", "PEL", "NonNeg", "ET_box",
                                 "Huber", "Linear", "IRLS", "IRLS_Monograph")) {
  ids <- Reduce(intersect, lapply(cmp, function(m) res$rep[res$method == m & res$ok]))
  do.call(rbind, lapply(cmp, function(m) {
    z <- res[res$method == m & res$rep %in% ids, ]
    data.frame(
      method               = m,
      n_matched            = nrow(z),
      pct_reps_any_bound   = 100 * mean(z$at_lo > 0 | z$at_up > 0),
      mean_pct_at_L        = 100 * mean(z$at_lo),
      mean_pct_at_U        = 100 * mean(z$at_up),
      max_pct_at_L         = 100 * max(z$at_lo),
      max_pct_at_U         = 100 * max(z$at_up),
      pct_reps_any_neg     = 100 * mean(z$neg > 0),
      mean_pct_units_neg   = 100 * mean(z$neg),
      median_min_g         = median(z$ming),
      min_min_g            = min(z$ming),
      pct_reps_inside_box  = 100 * mean(z$at_lo == 0 & z$at_up == 0),
      row.names = NULL)
  }))
}

make_tables <- function(res, cmp = c("HT","GREG", "ET", "PEL", "NonNeg", "ET_box", "Huber","Linear","IRLS","IRLS_Monograph")) {
  fail <- sapply(unique(res$method), function(m) 100*mean(!res$ok[res$method == m]))
  ids  <- Reduce(intersect, lapply(cmp, function(m) res$rep[res$method == m & res$ok]))
  mt   <- res[res$rep %in% ids & res$method %in% cmp, ]
  g0   <- mt[mt$method == "GREG", ]
  do.call(rbind, lapply(cmp, function(m) {
    z <- mt[mt$method == m, ]; z <- z[match(ids, z$rep), ]
    row <- data.frame(method = m, fail_pct = unname(fail[m]), n_matched = length(ids),
                      ESS_n = mean(z$essn), maxg_q95 = unname(quantile(z$maxg, .95)),
                      maxg_max = max(z$maxg), neg_pct = 100*mean(z$neg))
    for (y in ynames) {
      e <- z[[y]]; e0 <- g0[[y]][match(ids, g0$rep)]
      row[[paste0("RMSEr_", y)]] <- sqrt(mean(e^2))/sqrt(mean(e0^2))
      row[[paste0("q95_", y)]]   <- unname(quantile(abs(e), .95))
    }
    row
  }))
}


## Hardware / software record for the appendix
env_info <- function() {
  cpu <- tryCatch(switch(Sys.info()[["sysname"]],
    Linux   = sub(".*: ", "", system("grep -m1 'model name' /proc/cpuinfo", intern = TRUE)),
    Darwin  = system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
    Windows = Sys.getenv("PROCESSOR_IDENTIFIER"),
    NA), error = function(e) NA)
  pk <- c("survey", "quadprog", "osqp", "lpSolve", "Matrix", "bench")
  list(R = R.version.string, OS = utils::sessionInfo()$running, CPU = cpu,
       cores = parallel::detectCores(), BLAS = extSoftVersion()[["BLAS"]],
       LAPACK = La_library(),
       packages = sapply(pk, function(p) as.character(utils::packageVersion(p))))
}






bias_sd_table <- function(res, y = "Nonlinear",
                          cmp = c(
                            "HT","GREG", "ET", "PEL",
                            "NonNeg", "ET_box",
                            "Huber", "Linear","IRLS","IRLS_Monograph"
                          )) {
  ids <- Reduce(intersect, lapply(cmp, function(m) res$rep[res$method == m & res$ok]))
  g0  <- res[res$method == "GREG" & res$rep %in% ids, ]; g0 <- g0[order(g0$rep), y]
  do.call(rbind, lapply(cmp, function(m) {
    e <- res[res$method == m & res$rep %in% ids, ]; e <- e[order(e$rep), y]
    data.frame(method = m, n_matched = length(e),
               bias = mean(e), bias_se = sd(e)/sqrt(length(e)),    # Monte Carlo SE of the bias
               SD = sd(e), RMSE = sqrt(mean(e^2)),
               SD_ratio = sd(e)/sd(g0), RMSE_ratio = sqrt(mean(e^2))/sqrt(mean(g0^2)), row.names = NULL)
  }))
}



paired_rmse_boot <- function(res, method, ref = "GREG",
                             y = "Nonlinear",
                             nboot = 5000, seed = 2026) {
  
  # Extract successful replication-level errors
  a <- res[
    res$method == method & res$ok & is.finite(res[[y]]),
    c("rep", y), drop = FALSE
  ]
  
  b <- res[
    res$method == ref & res$ok & is.finite(res[[y]]),
    c("rep", y), drop = FALSE
  ]
  
  names(a)[2] <- "err_method"
  names(b)[2] <- "err_ref"
  
  # Match the same replication IDs
  if (anyDuplicated(a$rep) || anyDuplicated(b$rep)) {
    stop("Duplicate replication IDs found.")
  }
  
  z <- merge(a, b, by = "rep", all = FALSE, sort = TRUE)
  
  n <- nrow(z)
  
  #if (n < 2) {
   # stop("Not enough paired replications.")
  #}
  
  # Calculate paired RMSE statistics
  stat <- function(ii) {
    
    rmse_method <- sqrt(mean(z$err_method[ii]^2))
    rmse_ref    <- sqrt(mean(z$err_ref[ii]^2))
    
    c(
      RMSE_method = rmse_method,
      RMSE_reference = rmse_ref,
      RMSE_difference = rmse_method - rmse_ref,
      RMSE_ratio = rmse_method / rmse_ref
    )
  }
  
  # Original estimates
  estimate <- stat(seq_len(n))
  
  # Paired bootstrap over replication IDs
  set.seed(seed)
  
  boot <- t(replicate(nboot, {
    
    ii <- sample.int(n, size = n, replace = TRUE)
    
    stat(ii)
  }))
  
  colnames(boot) <- names(estimate)
  
  # Bootstrap percentile confidence intervals
  ci <- apply(
    boot, 2, quantile,
    probs = c(0.025, 0.975),
    names = FALSE
  )
  
  data.frame(
    method = method,
    reference = ref,
    outcome = y,
    n_pair = n,
    
    RMSE_method = unname(estimate["RMSE_method"]),
    RMSE_reference = unname(estimate["RMSE_reference"]),
    
    RMSE_difference = unname(estimate["RMSE_difference"]),
    MCSE_difference = sd(boot[, "RMSE_difference"]),
    difference_CI_low = ci[1, "RMSE_difference"],
    difference_CI_high = ci[2, "RMSE_difference"],
    
    RMSE_ratio = unname(estimate["RMSE_ratio"]),
    MCSE_ratio = sd(boot[, "RMSE_ratio"]),
    ratio_CI_low = ci[1, "RMSE_ratio"],
    ratio_CI_high = ci[2, "RMSE_ratio"]
  )
}


make_pi <- function(gamma, n) {
  f <- function(a) plogis(a + gamma*eta0)
  plogis(uniroot(function(a) sum(f(a)) - n, c(-30, 30))$root + gamma*eta0)
}


compare_three <- function(gamma = 1, n = 200,
                          lo = 0.1, up = 2,
                          seed = 5001) {
  
  set.seed(seed)
  
  pi_pop <- make_pi(gamma, n)
  S <- which(rbinom(N, 1, pi_pop) == 1)
  
  X <- X_pop[S, , drop = FALSE]
  d <- 1 / pi_pop[S]
  q <- 1 / d
  Y <- Y_pop[S, , drop = FALSE]
  
  lower <- lo * d
  upper <- up * d
  
  # Huber Newton does not return iterations.
  # Count iterations using a temporary tracing wrapper.
  newton_calls <- 0L
  
  trace_newton <- function(expr) {
    tracer <- quote({
      if (exists("newton_calls", inherits = TRUE)) {
        newton_calls <<- newton_calls + 1L
      }
    })
    
    trace("huber_newton_q",
          tracer = tracer,
          print = FALSE)
    
    on.exit(untrace("huber_newton_q"), add = TRUE)
    expr
  }
  
  # Run all three methods
  fits <- list(
    Huber = tryCatch({
      w <- huber_newton_q(X, b, d, q, lower, upper)
      
      list(
        w = as.numeric(w),
        iterations = attr(w, "iterations"),
        status = "ok"
      )
    }, error = function(e) {
      list(
        w = NULL,
        iterations = NA_integer_,
        status = conditionMessage(e)
      )
    }),
    
    IRLS = tryCatch(
      irls_huber_q(X, b, d,q=1/d,  lower, upper),
      error = function(e)
        list(w = NULL, iterations = NA_integer_,
             status = conditionMessage(e))
    ),
    
    IRLS_Monograph = tryCatch(
      irls_monograph(X, b, d, q, lower, upper),
      error = function(e)
        list(w = NULL, iterations = NA_integer_,
             status = conditionMessage(e))
    )
  )
  
  # Diagnostics
  summary <- do.call(rbind, lapply(names(fits), function(m) {
    
    fit <- fits[[m]]
    w <- fit$w
    
    if (is.null(w) || length(w) != length(d) ||
        any(!is.finite(w))) {
      return(data.frame(
        Method = m,
        Status = fit$status,
        Iterations = fit$iterations,
        Max_cal_error = NA_real_,
        Relative_cal_error = NA_real_,
        Min_ratio = NA_real_,
        Max_ratio = NA_real_,
        Objective = NA_real_,
        Linear = NA_real_,
        Nonlinear = NA_real_
      ))
    }
    
    err <- max(abs(crossprod(X, w) - b))
    rel <- err / (length(d) + max(abs(b)))
    
    est <- colSums(Y * w) / N
    
    data.frame(
      Method = m,
      Status = fit$status,
      Iterations = fit$iterations,
      Max_cal_error = err,
      Relative_cal_error = rel,
      Min_ratio = min(w / d),
      Max_ratio = max(w / d),
      Objective = 0.5 * sum(q * (w - d)^2),
      Linear = est["Linear"],
      Nonlinear = est["Nonlinear"],
      row.names = NULL
    )
  }))
  
  # Weight-by-weight comparison
  weights <- data.frame(
    Unit = S,
    Design_weight = d,
    Huber = if (!is.null(fits$Huber$w))
      fits$Huber$w else rep(NA_real_, length(d)),
    IRLS = if (!is.null(fits$IRLS$w))
      fits$IRLS$w else rep(NA_real_, length(d)),
    IRLS_Monograph =
      if (!is.null(fits$IRLS_Monograph$w))
        fits$IRLS_Monograph$w
    else rep(NA_real_, length(d))
  )
  
  weights$Diff_IRLS_Huber <-
    weights$IRLS - weights$Huber
  
  weights$Diff_Monograph_Huber <-
    weights$IRLS_Monograph - weights$Huber
  
  weights$Diff_IRLS_Monograph <-
    weights$IRLS - weights$IRLS_Monograph
  
  # Maximum absolute weight differences
  pairwise <- data.frame(
    Comparison = c(
      "IRLS vs Huber",
      "Monograph vs Huber",
      "IRLS vs Monograph"
    ),
    Max_abs_difference = c(
      max(abs(weights$Diff_IRLS_Huber)),
      max(abs(weights$Diff_Monograph_Huber)),
      max(abs(weights$Diff_IRLS_Monograph))
    )
  )
  
  list(
    summary = summary,
    weights = weights,
    pairwise = pairwise,
    sample_size = length(S),
    feasibility = check_feasibility(X, b, lower, upper)
  )
}



library(lpSolve)

select_bounds <- function(Xs, d, b,
                          lo0 = 0.5, up0 = 5,
                          margin = 0.01) {
  
  ns <- nrow(Xs)
  p <- ncol(Xs)
  
  # Variables: g_1,...,g_ns,L,U
  # w_i = d_i * g_i
  Aeq <- cbind(
    t(sweep(Xs, 1, d, "*")),
    matrix(0, p, 2)
  )
  
  # g_i >= L
  Alo <- cbind(diag(ns), rep(-1, ns), rep(0, ns))
  
  # g_i <= U
  Aup <- cbind(diag(ns), rep(0, ns), rep(-1, ns))
  
  Aouter <- matrix(0, 4, ns + 2)
  Aouter[1:2, ns + 1] <- 1
  Aouter[3:4, ns + 2] <- 1
  
  A <- rbind(Aeq, Alo, Aup, Aouter)
  
  fit <- lp(
    direction = "min",
    objective.in = c(rep(0, ns), -1, 1),
    const.mat = A,
    const.dir = c(
      rep("=", p),
      rep(">=", ns),
      rep("<=", ns),
      ">=", "<=", ">=", "<="
    ),
    const.rhs = c(
      b,
      rep(0, 2*ns),
      lo0, 1, 1, up0
    )
  )
  
  if (fit$status != 0)
    stop("Initial bounds are infeasible. Widen them.")
  
  Lstar <- fit$solution[ns + 1]
  Ustar <- fit$solution[ns + 2]
  
  # Small relaxation for numerical stability
  L <- max(lo0, Lstar - margin)
  U <- min(up0, Ustar + margin)
  
  list(
    Lstar = Lstar,
    Ustar = Ustar,
    L = L, U = U,
    lower_i = L*d,
    upper_i = U*d
  )
}



# ============================================================
# Espuny-Pujol, Morrissey & Williamson (2018)
# Algorithm 1: Range-restricted survey calibration
#
# Step 1: Minimum total absolute calibration error (LP)
# Step 2: Minimum quadratic distance subject to that error
#
# Requires: gurobi, Matrix
# ============================================================

GOalgorithm1 <- function(X, tX, N, d, lb, ub) {
  
  require(Matrix)
  require(gurobi)
  
  X <- as.matrix(X)
  
  n <- nrow(X)
  p <- ncol(X)
  
  stopifnot(
    length(tX) == p,
    length(d) == n,
    length(lb) == n,
    length(ub) == n,
    all(d > 0),
    all(lb <= ub)
  )
  
  X <- Matrix(X, sparse = TRUE)
  
  # Variables:
  # z = (w_1,...,w_n,e_1,...,e_p)
  #
  # e_j >= |sum_i X_ij*w_i - tX_j|
  
  # ----------------------------------------------------------
  # STEP 1: MINIMUM TOTAL ABSOLUTE ERROR (TAE)
  # ----------------------------------------------------------
  
  obj1 <- c(
    rep(0, n),
    rep(1, p)
  )
  
  A1 <- rbind(
    cbind(t(X), -Diagonal(p)),
    cbind(-t(X), -Diagonal(p)),
    cbind(
      Matrix(1, nrow = 1, ncol = n, sparse = TRUE),
      Matrix(0, nrow = 1, ncol = p, sparse = TRUE)
    )
  )
  
  sense1 <- c(
    rep("<", 2*p),
    "="
  )
  
  rhs1 <- c(
    tX,
    -tX,
    N
  )
  
  LB <- c(lb, rep(0, p))
  UB <- c(ub, rep(Inf, p))
  
  model1 <- list(
    A = A1,
    obj = obj1,
    rhs = rhs1,
    sense = sense1,
    lb = LB,
    ub = UB,
    vtype = rep("C", n + p),
    modelsense = "min"
  )
  
  params <- list(OutputFlag = 0)
  
  result1 <- gurobi(model1, params)
  
  if (result1$status != "OPTIMAL") {
    stop(paste("Stage 1 failed:", result1$status))
  }
  
  TAEmin <- sum(result1$x[(n + 1):(n + p)])
  
  cat("Minimum total absolute error:", TAEmin, "\n")
  
  # ----------------------------------------------------------
  # STEP 2: QUADRATIC CALIBRATION
  # ----------------------------------------------------------
  
  # Objective: sum_i w_i^2/d_i
  # Equivalent to sum_i (w_i-d_i)^2/d_i
  # because sum(w_i) = N is fixed.
  
  Q2 <- Diagonal(
    n + p,
    x = c(1/d, rep(0, p))
  )
  
  A2 <- rbind(
    cbind(t(X), -Diagonal(p)),
    cbind(-t(X), -Diagonal(p)),
    cbind(
      Matrix(0, nrow = 1, ncol = n, sparse = TRUE),
      Matrix(1, nrow = 1, ncol = p, sparse = TRUE)
    ),
    cbind(
      Matrix(1, nrow = 1, ncol = n, sparse = TRUE),
      Matrix(0, nrow = 1, ncol = p, sparse = TRUE)
    )
  )
  
  sense2 <- c(
    rep("<", 2*p + 1),
    "="
  )
  
  rhs2 <- c(
    tX,
    -tX,
    TAEmin,
    N
  )
  
  model2 <- list(
    Q = Q2,
    obj = rep(0, n + p),
    A = A2,
    rhs = rhs2,
    sense = sense2,
    lb = LB,
    ub = UB,
    vtype = rep("C", n + p),
    modelsense = "min"
  )
  
  result2 <- gurobi(model2, params)
  
  if (result2$status != "OPTIMAL") {
    stop(paste("Stage 2 failed:", result2$status))
  }
  
  w <- as.numeric(result2$x[1:n])
  
  # ----------------------------------------------------------
  # DIAGNOSTICS
  # ----------------------------------------------------------
  
  cal_error <- as.numeric(crossprod(X, w) - tX)
  
  cat("Final absolute calibration errors:\n")
  print(abs(cal_error))
  
  cat("Maximum calibration error:",
      max(abs(cal_error)), "\n")
  
  cat("Minimum weight:", min(w), "\n")
  cat("Maximum weight:", max(w), "\n")
  
  attr(w, "TAEmin") <- TAEmin
  
  return(w)
}

# ============================================================
# Espuny-Pujol et al. (2018), Algorithm 1
# CVXR reconstruction: NO GUROBI REQUIRED
# ============================================================


GO_algorithm1_CVXR <- function(
    X, b, d, lower, upper,
    mode = c("paper","exact"),
    eps = 1e-7,
    feas_tol = 1e-6,
    cal_tol = 1e-8,
    max_iter = 100000L) {
  
  mode <- match.arg(mode)
  
  X <- as.matrix(X)
  b <- as.numeric(b)
  d <- as.numeric(d)
  lower <- as.numeric(lower)
  upper <- as.numeric(upper)
  
  n <- nrow(X)
  p <- ncol(X)
  Npop <- b[1]
  
  stopifnot(
    length(b) == p,
    length(d) == n,
    length(lower) == n,
    length(upper) == n,
    all(d > 0),
    all(lower >= 0),
    all(lower <= upper),
    all(abs(X[, 1] - 1) < 1e-10)
  )
  
  # ===================================================
  # STAGE 1: Minimum total absolute calibration error
  # ===================================================
  
  w1 <- CVXR::Variable(n)
  e1 <- CVXR::Variable(p, nonneg = TRUE)
  
  r1 <- t(X) %*% w1 - b
  
  prob1 <- CVXR::Problem(
    CVXR::Minimize(sum(e1)),
    list(
      w1 >= lower,
      w1 <= upper,
      sum(w1) == Npop,
      r1 <= e1,
      r1 >= -e1
    )
  )
  
  TAEmin <- CVXR::psolve(
    prob1,
    solver = "HIGHS",
    verbose = FALSE
  )
  
  status1 <- CVXR::status(prob1)
  
  if (status1 != "optimal") {
    stop("Stage 1 status: ", status1)
  }
  
  TAEmin <- as.numeric(TAEmin)
  
  w_stage1 <- as.numeric(CVXR::value(w1))
  
  stage1_error <- sum(abs(
    as.vector(crossprod(X, w_stage1)) - b
  ))
  
 # cat("Stage 1 minimum TAE:", TAEmin, "\n")
  #cat("Stage 1 actual TAE:", stage1_error, "\n")
  
  # ===================================================
  # STAGE 2: Minimum quadratic calibration distance
  # ===================================================
  
  w2 <- CVXR::Variable(n)
  
  objective2 <- CVXR::Minimize(
    0.5 * CVXR::quad_form(
      w2 - d,
      diag(1 / d)
    )
  )
  
  if (mode == "exact") {
    
    # Exact calibration: no error variables needed
    
    if (TAEmin > feas_tol) {
      stop(
        "Exact calibration not established by Stage 1. ",
        "Minimum TAE = ", TAEmin
      )
    }
    
    constraints2 <- list(
      w2 >= lower,
      w2 <= upper,
      t(X) %*% w2 == b
    )
    
  } else {
    
    # Paper's minimum-TAE formulation
    
    e2 <- CVXR::Variable(p, nonneg = TRUE)
    
    r2 <- t(X) %*% w2 - b
    
    constraints2 <- list(
      w2 >= lower,
      w2 <= upper,
      sum(w2) == Npop,
      r2 <= e2,
      r2 >= -e2,
      sum(e2) <= TAEmin + eps
    )
  }
  
  prob2 <- CVXR::Problem(
    objective2,
    constraints2
  )
  
  CVXR::psolve(
    prob2,
    solver = "OSQP",
    eps_abs = 1e-8,
    eps_rel = 1e-8,
    max_iter = max_iter,
    verbose = FALSE
  )
  
  status2 <- CVXR::status(prob2)
  
  if (status2 != "optimal") {
    stop("Stage 2 status: ", status2)
  }
  
  w <- as.numeric(CVXR::value(w2))
  
  # ===================================================
  # DIAGNOSTICS
  # ===================================================
  
  err <- as.vector(crossprod(X, w)) - b
  
  max_err <- max(abs(err))
  
  rel_err <- max_err / (n + max(abs(b)))
  
  bound_error <- max(c(
    lower - w,
    w - upper,
    0
  ))
  
  if (mode == "exact" &&
      (rel_err > cal_tol || bound_error > 1e-7)) {
    stop(
      "Stage 2 returned a solution outside ",
      "the requested numerical tolerances."
    )
  }
  
  list(
    w = w,
    mode = mode,
    TAEmin = TAEmin,
    stage1_actual_TAE = stage1_error,
    stage1_status = status1,
    stage2_status = status2,
    calibration_error = max_err,
    relative_error = rel_err,
    bound_error = bound_error,
    min_ratio = min(w / d),
    max_ratio = max(w / d),
    objective = 0.5 * sum((w-d)^2 / d)
  )
}



bias_table_paper <- function(results, y = "Nonlinear",
                             methods = c(HT = "HT", GREG = "GREG", ET = "ET", PEL = "EL",
                                         NonNeg = "Nonnegative L2", ET_box = "Bounded ET",
                                         Huber = "Bounded quadratic L2"),
                             match_on = c("HT", "GREG", "ET", "PEL", "NonNeg", "ET_box",
                                          "Huber", "Linear", "IRLS", "IRLS_Monograph")) {
  out <- do.call(rbind, lapply(names(results), function(nm) {
    res <- results[[nm]]
    ids <- Reduce(intersect, lapply(match_on, function(m) res$rep[res$method == m & res$ok]))
    e_ref <- res[res$method == "GREG" & res$rep %in% ids, ]
    e_ref <- e_ref[order(e_ref$rep), y]
    do.call(rbind, lapply(names(methods), function(m) {
      e <- res[res$method == m & res$rep %in% ids, ]
      e <- e[order(e$rep), y]
      data.frame(gamma = sub("gamma=", "", nm), Method = methods[[m]], n = length(e),
                 Bias = mean(e), SD = sd(e), MCSE_Bias = sd(e) / sqrt(length(e)),
                 RMSE = sqrt(mean(e^2)),
                 RMSE_GREG = sqrt(mean(e^2)) / sqrt(mean(e_ref^2)))
    }))
  }))
  out
}

bias_latex <- function(tab) {
  for (g in unique(tab$gamma)) {
    z <- tab[tab$gamma == g, ]
    for (i in seq_len(nrow(z))) {
      cat(sprintf("%s & %s & $%.4f$ & %.3f & \\rev{%.4f} & %.3f & %.3f\\\\\n",
                  if (i == 1) g else " ", z$Method[i], z$Bias[i], z$SD[i],
                  z$MCSE_Bias[i], z$RMSE[i], z$RMSE_GREG[i]))
    }
    if (g != tail(unique(tab$gamma), 1)) cat("\\midrule\n")
  }
}

######## Replication scheme check (for the referee reply)
replication_check <- function(results,
                              match_on = c("HT", "GREG", "ET", "PEL", "NonNeg", "ET_box",
                                           "Huber", "Linear", "IRLS", "IRLS_Monograph")) {
  do.call(rbind, lapply(names(results), function(nm) {
    res <- results[[nm]]
    ids <- Reduce(intersect, lapply(match_on, function(m) res$rep[res$method == m & res$ok]))
    fails <- sapply(match_on, function(m) sum(!res$ok[res$method == m]))
    data.frame(scenario = nm, B_drawn = length(unique(res$rep)), B_matched = length(ids),
               total_failures = sum(fails))
  }))
}

######## Table rmse: RMSE ratio vs GREG with 95% paired bootstrap CI
rmse_ci_table <- function(results,
                          methods = c(HT = "HT", ET = "ET", PEL = "EL", NonNeg = "Nonnegative L2",
                                      ET_box = "Bounded ET", Huber = "Bounded quadratic L2"),
                          match_on = c("HT", "GREG", "ET", "PEL", "NonNeg", "ET_box",
                                       "Huber", "Linear", "IRLS", "IRLS_Monograph"),
                          nboot = 5000) {
  do.call(rbind, lapply(names(results), function(nm) {
    res <- results[[nm]]
    ids <- Reduce(intersect, lapply(match_on, function(m) res$rep[res$method == m & res$ok]))
    res <- res[res$rep %in% ids, ]
    do.call(rbind, lapply(ynames, function(y) do.call(rbind, lapply(names(methods), function(m) {
      r <- paired_rmse_boot(res, method = m, ref = "GREG", y = y, nboot = nboot, seed = 2026)
      data.frame(gamma = sub("gamma=", "", nm), outcome = y, Method = methods[[m]],
                 n_pair = r$n_pair, ratio = r$RMSE_ratio, MCSE = r$MCSE_ratio,
                 CI_low = r$ratio_CI_low, CI_high = r$ratio_CI_high)
    }))))
  }))
}

rmse_latex <- function(tab, gam = c("0", "0.5", "1"), outcomes = ynames) {
  cat("GREG &", paste(rep("1.000", length(gam) * length(outcomes)), collapse = " & "), "\\\\\n")
  for (m in unique(tab$Method)) {
    cells <- unlist(lapply(outcomes, function(y) sapply(gam, function(g) {
      z <- tab[tab$Method == m & tab$outcome == y & tab$gamma == g, ]
      sprintf("%.3f {\\scriptsize[%.3f, %.3f]}", z$ratio, z$CI_low, z$CI_high)
    })))
    cat(m, "&", paste(cells, collapse = " & "), "\\\\\n")
  }
}

rmse_table_tex <- function(tab, file = "tab_rmse.tex",
                           gam = c("0", "0.5", "1"), outcomes = ynames) {
  L <- c("\\begin{table}[ht]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}",
         paste0("\\caption{RMSE relative to GREG, $\\mathrm{RMSE}(\\text{method})/\\mathrm{RMSE}(\\text{GREG})$. ",
                "Values in brackets are 95\\% paired bootstrap intervals (5000 resamples of the $B=1000$ ",
                "independent replications; GREG and each method are evaluated on the same samples). ",
                "Values below 1 favour the method; an interval excluding 1 indicates a difference ",
                "beyond Monte Carlo error.}"),
         "\\label{tab:rmse}", "\\begin{tabular}{lcccccc}", "\\toprule",
         " & \\multicolumn{3}{c}{Linear outcome $Y_1$} & \\multicolumn{3}{c}{Nonlinear outcome $Y_2$}\\\\",
         "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
         "Method & $\\gamma=0$ & $\\gamma=0.5$ & $\\gamma=1$ & $\\gamma=0$ & $\\gamma=0.5$ & $\\gamma=1$\\\\",
         "\\midrule",
         paste0("GREG & ", paste(rep("1.000", length(gam) * length(outcomes)), collapse = " & "), "\\\\"))
  for (m in unique(tab$Method)) {
    z  <- unlist(lapply(outcomes, function(y) lapply(gam, function(g)
      tab[tab$Method == m & tab$outcome == y & tab$gamma == g, ])), recursive = FALSE)
    r  <- sapply(z, function(x) sprintf("%.3f", x$ratio))
    ci <- sapply(z, function(x) sprintf("{\\scriptsize[%.3f, %.3f]}", x$CI_low, x$CI_high))
    L  <- c(L, "\\addlinespace",
            paste0(m, " & ", paste(r, collapse = " & "), "\\\\"),
            paste0("   & ", paste(ci, collapse = " & "), "\\\\"))
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(L, file)
  invisible(file)
}

######## Table bias: compute
bias_table_paper <- function(results, y = "Nonlinear",
                             methods = c(HT = "HT", GREG = "GREG", ET = "ET", PEL = "EL",
                                         NonNeg = "Nonnegative L2", ET_box = "Bounded ET",
                                         Huber = "Bounded quadratic L2"),
                             match_on = c("HT", "GREG", "ET", "PEL", "NonNeg", "ET_box",
                                          "Huber", "Linear", "IRLS", "IRLS_Monograph")) {
  do.call(rbind, lapply(names(results), function(nm) {
    res <- results[[nm]]
    ids <- Reduce(intersect, lapply(match_on, function(m) res$rep[res$method == m & res$ok]))
    e_ref <- res[res$method == "GREG" & res$rep %in% ids, ]
    e_ref <- e_ref[order(e_ref$rep), y]
    do.call(rbind, lapply(names(methods), function(m) {
      e <- res[res$method == m & res$rep %in% ids, ]
      e <- e[order(e$rep), y]
      data.frame(gamma = sub("gamma=", "", nm), Method = methods[[m]], n = length(e),
                 Bias = mean(e), SD = sd(e), MCSE_Bias = sd(e) / sqrt(length(e)),
                 RMSE = sqrt(mean(e^2)),
                 RMSE_GREG = sqrt(mean(e^2)) / sqrt(mean(e_ref^2)))
    }))
  }))
}

######## Table bias: write LaTeX file
bias_table_tex <- function(tab, file = "tab_bias.tex", outcome_label = "nonlinear outcome $Y_2$") {
  B_txt <- formatC(max(tab$n), big.mark = "{,}", format = "d")
  L <- c("\\begin{table}[ht]", "\\centering",
         paste0("\\caption{Bias, SD and RMSE for the ", outcome_label, ". ",
                "\\rev{Based on $B=", B_txt, "$ independent replications per scenario; all samples ",
                "were retained and all methods succeeded in every replication. ",
                "MCSE(Bias) $=\\mathrm{SD}/\\sqrt{B}$.}}"),
         "\\label{tab:bias}", "\\small", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{clrcccc}", "\\toprule",
         "$\\gamma$ & Method & Bias & SD & \\rev{MCSE(Bias)} & RMSE & RMSE/GREG\\\\",
         "\\midrule")
  gams <- unique(tab$gamma)
  for (g in gams) {
    z <- tab[tab$gamma == g, ]
    for (i in seq_len(nrow(z))) {
      L <- c(L, sprintf("%s & %s & $%.4f$ & %.3f & \\rev{%.4f} & %.3f & %.3f\\\\",
                        if (i == 1) g else " ", z$Method[i], z$Bias[i], z$SD[i],
                        z$MCSE_Bias[i], z$RMSE[i], z$RMSE_GREG[i]))
    }
    if (g != tail(gams, 1)) L <- c(L, "\\midrule")
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(L, file)
  invisible(file)
}

lab <- c(HT = "HT", GREG = "GREG", ET = "ET", PEL = "EL", NonNeg = "Nonnegative L2",
         ET_box = "Bounded ET", Huber = "Bounded quadratic L2")
gtx <- c("0", "0.5", "1")
hdr_g <- "$\\gamma=0$ & $\\gamma=0.5$ & $\\gamma=1$"

######## Table ESS (existing, now with HT)
ess_table_tex <- function(results, file = "tab_ess.tex") {
  mt <- lapply(results, make_tables)
  L <- c("\\begin{table}[ht]", "\\centering",
         "\\caption{Mean relative effective sample size ESS$/n$ and 95th percentile of the maximum adjustment factor $\\max_i\\omega_i/d_i$.}",
         "\\label{tab:ess}", "\\begin{tabular}{lcccccc}", "\\toprule",
         " & \\multicolumn{3}{c}{ESS$/n$} & \\multicolumn{3}{c}{95th pct.\\ of $\\max_i\\omega_i/d_i$}\\\\",
         "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
         paste0("Method & ", hdr_g, " & ", hdr_g, "\\\\"), "\\midrule")
  for (m in names(lab)) {
    e <- sapply(mt, function(t) t$ESS_n[t$method == m])
    q <- sapply(mt, function(t) t$maxg_q95[t$method == m])
    L <- c(L, paste0(lab[[m]], " & ", paste(sprintf("%.3f", e), collapse = " & "), " & ",
                     paste(sprintf("%.2f", q), collapse = " & "), "\\\\"))
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file)
}

######## Table bounds (new): bound activity + negative GREG weights
bounds_table_tex <- function(results, file = "tab_bounds.tex",
                             mA = c("GREG", "ET", "PEL", "NonNeg", "ET_box", "Huber")) {
  wt <- lapply(results, weight_table)
  L <- c("\\begin{table}[ht]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\caption{Bound activity and negative weights under $[L,U]=[0.5,2.5]$. Panel A: for the bounded methods, percentage of units with $\\omega_i/d_i$ at a bound; for GREG, ET, EL and nonnegative L2, percentage outside $[0.5,2.5]$. ``Active'': at least one unit at or outside a bound. ``Max'' is the maximum over replications. Panel B: GREG weights.}",
         "\\label{tab:bounds}", "\\begin{tabular}{llccccc}", "\\toprule",
         "\\multicolumn{7}{l}{\\emph{Panel A: bound activity}}\\\\[2pt]",
         " & & \\% reps & \\multicolumn{2}{c}{Mean \\% of units} & \\multicolumn{2}{c}{Max \\% of units}\\\\",
         "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
         "$\\gamma$ & Method & active & $\\le L$ & $\\ge U$ & $\\le L$ & $\\ge U$\\\\",
         "\\midrule")
  for (k in seq_along(wt)) {
    t <- wt[[k]]
    for (i in seq_along(mA)) {
      r <- t[t$method == mA[i], ]
      L <- c(L, sprintf("%s & %s & %.0f & %.2f & %.2f & %.2f & %.2f\\\\",
                        if (i == 1) gtx[k] else " ", lab[[mA[i]]], r$pct_reps_any_bound,
                        r$mean_pct_at_L, r$mean_pct_at_U, r$max_pct_at_L, r$max_pct_at_U))
    }
    if (k < length(wt)) L <- c(L, "\\addlinespace")
  }
  L <- c(L, "\\midrule", "\\multicolumn{7}{l}{\\emph{Panel B: negative GREG weights}}\\\\[2pt]",
         " & & \\% reps & Mean \\% units & \\multicolumn{2}{c}{$\\min_i \\omega_i/d_i$} & \\% reps\\\\",
         "\\cmidrule(lr){5-6}",
         "$\\gamma$ & & $\\omega_i<0$ & negative & median & min & in $[L,U]$\\\\", "\\midrule")
  for (k in seq_along(wt)) {
    r <- wt[[k]][wt[[k]]$method == "GREG", ]
    L <- c(L, sprintf("%s & & %.0f & %.2f & $%.2f$ & $%.2f$ & %.0f\\\\", gtx[k],
                      r$pct_reps_any_neg, r$mean_pct_units_neg, r$median_min_g,
                      r$min_min_g, r$pct_reps_inside_box))
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file)
}




sens_table_tex <- function(sens_results, file = "tab_bound_sens.tex", mm = c("Huber", "ET_box")) {
  cell <- function(res, m) {
    ids <- intersect(res$rep[res$method == m & res$ok], res$rep[res$method == "GREG" & res$ok])
    z  <- res[res$method == m & res$rep %in% ids, ];      z  <- z[order(z$rep), ]
    z0 <- res[res$method == "GREG" & res$rep %in% ids, ]; z0 <- z0[order(z0$rep), ]
    c(fail = 100 * mean(!res$ok[res$method == m]),
      act  = 100 * mean(z$at_lo > 0 | z$at_up > 0),
      r1   = sqrt(mean(z[[ynames[1]]]^2)) / sqrt(mean(z0[[ynames[1]]]^2)),
      r2   = sqrt(mean(z[[ynames[2]]]^2)) / sqrt(mean(z0[[ynames[2]]]^2)))
  }
  L <- c("\\begin{table}[ht]", "\\centering", "\\small", "\\setlength{\\tabcolsep}{4pt}",
         "\\caption{Sensitivity to prespecified bounds $[L,U]$ (fixed before analysis), $B=1000$ replications per setting. Fail: \\% of replications without a valid solution. Active: \\% of replications with at least one unit at a bound. RMSE ratios relative to GREG on the same replications.}",
         "\\label{tab:bound-sens}", "\\begin{tabular}{llcccccccc}", "\\toprule",
         " & & \\multicolumn{4}{c}{Bounded quadratic L2} & \\multicolumn{4}{c}{Bounded ET}\\\\",
         "\\cmidrule(lr){3-6}\\cmidrule(lr){7-10}",
         "$\\gamma$ & $[L,U]$ & Fail & Active & $Y_1$ & $Y_2$ & Fail & Active & $Y_1$ & $Y_2$\\\\", "\\midrule")
  for (k in seq_along(gtx)) {
    for (j in seq_along(sens_results)) {
      res <- sens_results[[j]][[k]]
      v <- unlist(lapply(mm, function(m) cell(res, m)))
      L <- c(L, sprintf("%s & $%s$ & %.0f & %.0f & %.3f & %.3f & %.0f & %.0f & %.3f & %.3f\\\\",
                        if (j == 1) gtx[k] else " ", names(sens_results)[j],
                        v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]))
    }
    if (k < length(gtx)) L <- c(L, "\\addlinespace")
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file)
}

## helper: 5.35e-09 -> $5.4\times10^{-9}$
sci <- function(x) {
  if (is.na(x)) return("--")
  if (x == 0) return("0")
  e <- floor(log10(abs(x))); sprintf("$%.1f\\times10^{%d}$", x / 10^e, e)
}

######## Main table: Table time
time_table_tex <- function(results, file = "tab_time.tex", ref = "Huber", time_reps = 5) {
  n_samp <- sum(!is.na(results[[1]]$med_ms[results[[1]]$method == ref]))
  L <- c("\\begin{table}[ht]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         sprintf(paste0("\\caption{Computing time per calibration ($n\\approx500$, $[L,U]=[0.5,2.5]$), ",
                        "based on %d fixed samples per scenario with each solver timed %d times per sample. ",
                        "ms: median over samples of the per-sample median time in milliseconds, with the interquartile ",
                        "range over samples below. Ratio: median per-sample ratio to Huber Newton. Timed operation: one ",
                        "call from in-memory $(X,b,d,L,U)$ to a returned weight vector, including construction of ",
                        "\\texttt{survey} design objects, QP matrices and the LP phase~1 of the primal active-set method; ",
                        "``of which'' rows time the construction step alone. Success: \\%% of replications returning weights ",
                        "that pass the common calibration and bound checks.}"), n_samp, time_reps),
         "\\label{tab:time}", "\\begin{tabular}{lccccccc}", "\\toprule",
         " & \\multicolumn{2}{c}{$\\gamma=0$} & \\multicolumn{2}{c}{$\\gamma=0.5$} & \\multicolumn{2}{c}{$\\gamma=1$} & \\\\",
         "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
         "Method & ms & Ratio & ms & Ratio & ms & Ratio & Success (\\%)\\\\", "\\midrule")
  for (m in names(paper_methods)) {
    top <- bot <- character(0)
    for (nm in names(results)) {
      res <- results[[nm]]
      zs <- res[res$method == m   & res$ok & !is.na(res$med_ms), c("rep", "med_ms")]
      rr <- res[res$method == ref & res$ok & !is.na(res$med_ms), c("rep", "med_ms")]
      pr <- merge(zs, rr, by = "rep", suffixes = c("", "_ref"))
      top <- c(top, sprintf("%.2f", median(zs$med_ms)), sprintf("%.2f", median(pr$med_ms / pr$med_ms_ref)))
      bot <- c(bot, sprintf("{\\scriptsize[%.2f, %.2f]}", quantile(zs$med_ms, .25), quantile(zs$med_ms, .75)), "")
    }
    is_setup <- grepl("_setup", m)
    succ <- if (is_setup) "--" else {
      a <- do.call(rbind, lapply(results, function(r) r[r$method == m, ])); sprintf("%.0f", 100 * mean(a$ok)) }
    name <- gsub("_", "\\\\_", paper_methods[[m]])
    if (is_setup) name <- paste0("\\quad ", trimws(name))
    if (m == "Direct_QP_setup") L <- c(L, "\\midrule")
    L <- c(L, paste0(name, " & ", paste(top, collapse = " & "), " & ", succ, "\\\\"),
           paste0(" & ", paste(bot, collapse = " & "), " & \\\\"))
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file)
}

######## Appendix: external checks
time_checks_tex <- function(results, file = "tab_time_checks.tex") {
  tc <- time_table_checks(results)
  L <- c("\\begin{table}[ht]", "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         paste0("\\caption{Common external checks on the timed samples, pooled over scenarios. ",
                "Calibration residual $r(\\omega)=\\|X^\\top\\omega-b\\|_\\infty/(n+\\|b\\|_\\infty)$; bound violation ",
                "$\\max_i\\{(L_i-\\omega_i)_+,(\\omega_i-U_i)_+\\}/d_i$. Objective and weight differences are relative to ",
                "the Goldfarb--Idnani solution of the same bounded quadratic problem (not applicable to bounded ET, ",
                "which uses a different distance). Rel.\\ IQR: median within-sample IQR/median over repeated runs.}"),
         "\\label{tab:time-checks}", "\\begin{tabular}{lccccccc}", "\\toprule",
         "Method & \\multicolumn{2}{c}{Iterations} & Rel.\\ IQR & Max $r(\\omega)$ & Max bound & Max $|\\Delta Q|/Q$ & Max $|\\Delta\\omega_i|$\\\\",
         "\\cmidrule(lr){2-3}", " & median & max & & & violation & & \\\\", "\\midrule")
  for (i in seq_len(nrow(tc))) {
    r <- tc[i, ]
    it <- function(x) if (is.na(x) || !is.finite(x)) "--" else sprintf("%g", x)
    L <- c(L, paste(gsub("_", "\\\\_", r$Method), it(r$Median_iter), it(r$Max_iter),
                    sprintf("%.3f", r$Within_rel_IQR), sci(r$Max_cal_resid), sci(r$Max_bound_viol),
                    sci(r$Max_obj_reldiff), sci(r$Max_abs_dw), sep = " & ") |> paste0("\\\\"))
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file)
}

######## Appendix: hardware/software paragraph
env_paragraph <- function(file = "env_paragraph.tex") {
  e <- env_info(); p <- e$packages
  txt <- sprintf(paste0("All timings were obtained in %s on %s with an %s (%d logical cores), ",
                        "using BLAS/LAPACK %s restricted to a single thread, and packages %s. Times were measured with ",
                        "\\texttt{bench::mark} after one untimed warm-up call."),
                 e$R, e$OS, e$CPU, e$cores, basename(e$BLAS),
                 paste(sprintf("\\texttt{%s}~%s", names(p), p), collapse = ", "))
  writeLines(txt, file)
}


