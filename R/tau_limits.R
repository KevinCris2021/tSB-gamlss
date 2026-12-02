# Historical piecewise boundary API. Not used by the regular GAMLSS family.
.tau_args <- function(a) {
  if (!all(vapply(a, is.numeric, logical(1)))) stop("Arguments must be numeric.")
  if (any(lengths(a) == 0L)) return(NULL)
  n <- max(lengths(a))
  if (any(!lengths(a) %in% c(1L, n))) stop("Arguments must have length 1 or n.")
  lapply(a, function(x) rep_len(as.numeric(x), n))
}

.tau_parameters <- function(a, umbral) {
  if (!is.numeric(umbral) || length(umbral) != 1L ||
      !is.finite(umbral) || umbral <= 0 ||
      any(!is.finite(a$mu) | a$mu <= 0 | a$mu >= 1) ||
      any(!is.finite(a$phi) | a$phi <= 0) || anyNA(a$eta_tau) ||
      any(!is.finite(a$m) | a$m < 1 | a$m != floor(a$m)))
    stop("Parameters outside their domain.")
  region <- ifelse(a$eta_tau <= -umbral, "SB",
                   ifelse(a$eta_tau >= umbral, "tSB0", "tSB"))
  tau <- plogis(a$eta_tau)
  tau[region == "SB"] <- 0
  tau[region == "tSB0"] <- 1
  # Use both logistic tails to avoid cancellation for a large predictor.
  jac <- plogis(a$eta_tau) * plogis(-a$eta_tau)
  jac[region != "tSB"] <- 0
  list(tau = tau, jac = jac, region = region)
}

tSB_tau_moments <- function(z, m, mu, phi, eta_tau,
                            regla = .default_rule(), umbral = 35) {
  regla <- .tSB_rule(regla)
  a <- .tau_args(list(z=z, m=m, mu=mu, phi=phi, eta_tau=eta_tau))
  if (is.null(a)) return(data.frame(log_prob=numeric(0),
    score_eta_mu=numeric(0), score_eta_phi=numeric(0),
    score_eta_tau=numeric(0), region=character(0)))
  t <- .tau_parameters(a, umbral)
  if (any(!is.finite(a$z) | a$z < 0 | a$z > a$m | a$z != floor(a$z)))
    stop("z must be an integer count within [0,m].")
  r <- tsb_moments_v2_cpp(a$z, a$m, a$mu, a$phi, t$tau,
                          regla$nodes, regla$weights, TRUE)
  ans <- data.frame(log_prob=r$log_prob, score_eta_mu=r$score[,1L],
    score_eta_phi=r$score[,2L], score_eta_tau=r$score[,3L]*t$jac,
    region=t$region, stringsAsFactors=FALSE)
  ans$score_eta_tau[t$region != "tSB"] <- 0
  if (any(!is.finite(as.matrix(ans[,1:4])))) stop("Non-finite log-PMF or scores.")
  ans
}

dtSB_eta_tau <- function(x, mu, sigma, eta_tau, bd, log=FALSE,
                         regla=.default_rule(), umbral=35) {
  if (!is.logical(log) || length(log)!=1L || is.na(log)) stop("Invalid log flag.")
  regla <- .tSB_rule(regla)
  a <- .tau_args(list(x=x, m=bd, mu=mu, phi=sigma, eta_tau=eta_tau))
  if (is.null(a)) return(numeric(0))
  t <- .tau_parameters(a, umbral)
  lp <- rep(-Inf, length(a$x)); lp[is.na(a$x)] <- NA_real_
  i <- which(is.finite(a$x) & a$x >= 0 & a$x <= a$m & a$x == floor(a$x))
  if (length(i)) lp[i] <- tsb_moments_v2_cpp(a$x[i], a$m[i], a$mu[i],
    a$phi[i], t$tau[i], regla$nodes, regla$weights, FALSE)$log_prob
  if (log) lp else exp(lp)
}

dtSB_tau <- function(x, mu, sigma, tau, bd, log=FALSE,
                      regla=.default_rule(), umbral=35) {
  if (!is.numeric(tau) || anyNA(tau) || any(tau < 0 | tau > 1))
    stop("tau must lie in [0,1].")
  dtSB_eta_tau(x, mu, sigma, qlogis(tau), bd, log, regla, umbral)
}

tSB_tau_information <- function(m, mu, phi, eta_tau,
                                 regla=.default_rule(), umbral=35,
                                 tolerancia_masa=1e-6) {
  regla <- .tSB_rule(regla)
  a <- .tau_args(list(m=m, mu=mu, phi=phi, eta_tau=eta_tau))
  if (is.null(a)) stop("Empty arguments.")
  if (!is.numeric(tolerancia_masa) || length(tolerancia_masa)!=1L ||
      !is.finite(tolerancia_masa) || tolerancia_masa <= 0) stop("Invalid mass tolerance.")
  t <- .tau_parameters(a, umbral)
  if (any(a$m > .Machine$integer.max - 1L)) stop("m is too large.")
  r <- tsb_information_v2_cpp(a$m, a$mu, a$phi, t$tau,
                              regla$nodes, regla$weights, FALSE)
  nm <- c("eta_mu", "eta_phi", "eta_tau")
  I <- r$information; E <- r$mean_score
  for (i in seq_along(a$m)) {
    j <- c(1, 1, t$jac[i])
    I[,,i] <- I[,,i] * outer(j,j)
    E[i,] <- E[i,] * j
  }
  dimnames(I) <- list(nm,nm,NULL); colnames(E) <- nm
  if (any(!is.finite(I)) || any(!is.finite(E)) || any(!is.finite(r$mass)) ||
      max(abs(r$mass - 1)) > tolerancia_masa)
    stop("Invalid information or normalization: check the GL rule.")
  list(information=I, expected_score=E, mass=r$mass)
}
