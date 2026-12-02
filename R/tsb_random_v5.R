# Experimental exact-in-law simulation of SB/tSB/tSB0, using the
# transformed deviation. Independent of GL quadrature and of Rcpp.
# sigma = phi (dispersion), nu = Inf (SB), nu = 0 (tSB0).

.tsb_random_args_v5 <- function(n, mu, sigma, nu, bd = NULL) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n < 0 || n != floor(n) || n > .Machine$integer.max) {
    stop("n must be one non-negative integer.")
  }
  a <- list(mu = mu, sigma = sigma, nu = nu)
  if (!is.null(bd)) a$bd <- bd
  if (!all(vapply(a, is.numeric, logical(1)))) stop("Parameters must be numeric.")
  if (any(!lengths(a) %in% c(1L, n))) stop("Parameter lengths must be 1 or n.")
  stopifnot(all(is.finite(mu) & mu > 0 & mu < 1),
            all(is.finite(sigma) & sigma > 0),
            all(!is.na(nu) & nu >= 0))
  if (!is.null(bd)) {
    stopifnot(all(is.finite(bd) & bd >= 0 & bd == floor(bd)))
  }
  lapply(a, rep_len, length.out = as.integer(n))
}

# Draw W, the continuous binomial mixing probability.
.tsb_draw_w_v5 <- function(mu, sigma, nu) {
  n <- length(mu)
  if (n == 0L) return(numeric(0))
  tau <- 1 / (1 + nu)
  df <- 2 + 2 / tau
  # Absolute value of the symmetric reference density g_tau.
  # Infinite df is the normal limit; avoid relying on rt(..., Inf).
  z <- numeric(n)
  normal <- !is.finite(df)
  if (any(normal)) z[normal] <- abs(rnorm(sum(normal)))
  if (any(!normal)) {
    z[!normal] <- abs(rt(sum(!normal), df = df[!normal])) /
      sqrt(1 + tau[!normal])
  }
  # t = asinh(z * sqrt(phi * mu * (1-mu)) / 2).
  # Use log scale for the product inside the square root.
  t <- asinh((z / 2) * exp((log(sigma) + log(mu) + log1p(-mu)) / 2))
  # J(z)/2 = [(1-mu) + mu*exp(2t)]/[1+exp(2t)].
  # Convex combination avoids cancellation in very small sign probabilities.
  p_pos <- (1 - mu) * plogis(-2 * t) + mu * plogis(2 * t)
  signo <- ifelse(runif(n) < p_pos, 1, -1)
  plogis(qlogis(mu) + 2 * signo * t)
}

# Expose the mixing variable for validation of the hierarchical sampler.
rW_tSB_v5 <- function(n, mu = .5, sigma = 1, nu = 1) {
  a <- .tsb_random_args_v5(n, mu, sigma, nu)
  .tsb_draw_w_v5(a$mu, a$sigma, a$nu)
}

# Public experimental count generators. No dependency on V4 functions.
rtSB_v5 <- function(n, mu = .5, sigma = 1, nu = 1, bd = 10) {
  a <- .tsb_random_args_v5(n, mu, sigma, nu, bd)
  if (n == 0L) return(numeric(0))
  w <- .tsb_draw_w_v5(a$mu, a$sigma, a$nu)
  rbinom(n, size = a$bd, prob = w)
}

rSB_v5 <- function(n, mu = .5, sigma = 1, bd = 10) {
  rtSB_v5(n, mu, sigma, nu = Inf, bd = bd)
}
