# Nbiome runtime patch for SparseDOSSA2 (commit 26a998a): vectorised estimate_errors().
# The original calls estimate_one_error() once per spline region via Rmpfr::sapplyMpfr, and the
# per-element S4 object construction costs ~70% of fit time. Same MPFR element-wise arithmetic,
# so results are unchanged (verified bit-identical in bench/sd2).
local({
  estimate_errors_vec <- function(knots_diff, slopes, precBits) {
    n <- length(knots_diff)
    if (n != length(slopes) - 2) stop("Length of knots_diff and slopes should agree!")
    s1 <- slopes[seq_len(n)]; s2 <- slopes[seq_len(n) + 1L]; s3 <- slopes[seq_len(n) + 2L]
    x3 <- knots_diff; y3 <- x3 * s2
    mono <- as.logical((s1 <= s2 & s2 <= s3) | (s1 >= s2 & s2 >= s3))
    same <- as.logical(s1 == s3)
    out <- abs(x3 * y3) / 2
    i <- which(mono & !same)
    if (length(i)) {
      x2 <- (s3[i] * x3[i] - y3[i]) / (s3[i] - s1[i]); y2 <- x2 * s1[i]
      out[i] <- abs(x2 * y3[i] - x3[i] * y2) / 2
    }
    i0 <- which(mono & same)
    if (length(i0)) out[i0] <- Rmpfr::mpfr(0, precBits = precBits)
    out
  }
  ns <- asNamespace("SparseDOSSA2")
  unlockBinding("estimate_errors", ns); assign("estimate_errors", estimate_errors_vec, envir = ns); lockBinding("estimate_errors", ns)
})

# Optional fast E-step (options(nbiome.sd2_fast = TRUE)): get_es() in double precision.
# The original integrates a piecewise-linear spline as differences of polynomial terms, which cancels
# catastrophically in doubles and so needs 200-bit MPFR. Here each segment's integral uses the exact
# closed form (trapezoid-type expressions), which is stable in doubles. Same knots, same adaptive
# refinement and stopping rule; results agree with the MPFR version to rounding error, except where a
# tolerance check lands on the other side of the threshold.
local({
  ns <- asNamespace("SparseDOSSA2")
  err_dbl <- function(h, s) {           # vectorised estimate_one_error in doubles; s has length(h) + 2
    n <- length(h); s1 <- s[1:n]; s2 <- s[2:(n + 1)]; s3 <- s[3:(n + 2)]
    y3 <- h * s2; out <- abs(h * y3) / 2
    mono <- (s1 <= s2 & s2 <= s3) | (s1 >= s2 & s2 >= s3)
    i <- which(mono & s1 != s3)
    if (length(i)) { x2 <- (s3[i] * h[i] - y3[i]) / (s3[i] - s1[i]); out[i] <- abs(x2 * y3[i] - h[i] * x2 * s1[i]) / 2 }
    out[mono & s1 == s3] <- 0
    out
  }
  get_es_fast <- function(x, pi0, mu, sigma, Omega, Sigma, control) {
    time_start <- Sys.time()
    control <- do.call(ns$control_integrate, control)
    limits <- ns$get_intLimits(x = x, pi0 = pi0, mu = mu, sigma = sigma, Omega = Omega, Sigma = Sigma, maxit = control$maxit_limits)
    f <- function(k) ns$vintegrand_dx(k, pi0 = pi0, x = x, mu = mu, sigma = sigma, Omega = Omega, Sigma = Sigma)
    kn <- c(limits[1], limits[2]); v <- f(kn); neval <- 2; errs <- Inf
    repeat {
      i <- which(errs == max(errs))[1]
      knew <- (kn[i] + kn[i + 1]) / 2
      kn <- c(kn[1:i], knew, kn[(i + 1):neval]); v <- c(v[1:i], f(knew), v[(i + 1):neval]); neval <- neval + 1
      h <- diff(kn); slope <- diff(v) / h
      integral_dx <- sum(h * (v[-neval] + v[-1]) / 2)
      errs <- err_dbl(h, c(0, slope, 0)); error_dx <- sum(errs)
      if (neval >= control$max_eval) break
      if (integral_dx < 0) stop("Negative integration values; something went wrong!")
      if (integral_dx > 0) if (error_dx / abs(integral_dx) < control$rel_tol | error_dx < control$abs_tol) break
    }
    a <- kn[-neval]; b <- kn[-1]; va <- v[-neval]; vb <- v[-1]
    integral_eloga <- sum(h / 6 * (va * (2 * a + b) + vb * (a + 2 * b)))
    integral_eloga2 <- sum(h / 12 * (va * (3 * a^2 + 2 * a * b + b^2) + vb * (a^2 + 2 * a * b + 3 * b^2)))
    error_eloga <- sum(abs(h * (vb * b - va * a)))
    error_eloga2 <- sum(abs(h * (vb * b^2 - va * a^2)))
    w <- v * exp(kn); wa <- w[-neval]; wb <- w[-1]
    integral_ea <- sum(h * (wa + wb) / 2)
    error_ea <- sum(abs(h * (wb - wa)))
    c(ea = integral_ea / integral_dx, dx = integral_dx, logLik = log(integral_dx) - sum(log(x[x > 0])),
      eloga = integral_eloga / integral_dx, eloga2 = integral_eloga2 / integral_dx,
      error_ea = error_ea, error_dx = error_dx, error_eloga = error_eloga, error_eloga2 = error_eloga2,
      time = as.numeric(Sys.time() - time_start, units = "secs"))
  }
  if (isTRUE(getOption("nbiome.sd2_fast"))) {
    unlockBinding("get_es", ns); assign("get_es", get_es_fast, envir = ns); lockBinding("get_es", ns)
  }
})
