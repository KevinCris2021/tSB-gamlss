tSB <- function(mu.link="logit", sigma.link="log", nu.link="log",
                regla=.default_rule()) {
  if (!identical(mu.link,"logit") || !identical(sigma.link,"log") || !identical(nu.link,"log"))
    stop("Only logit/log/log links are supported.")
  crear_familia_directa(.backend(regla), TRUE)
}
dtSB <- function(x,mu=.5,sigma=1,nu=1,bd=10,log=FALSE,regla=.default_rule())
  .backend(regla)$distribuciones$dtSB_v4(x,mu,sigma,nu,bd,log)
ptSB <- function(q,mu=.5,sigma=1,nu=1,bd=10,lower.tail=TRUE,log.p=FALSE,regla=.default_rule())
  .backend(regla)$distribuciones$ptSB_v4(q,mu,sigma,nu,bd,lower.tail,log.p)
qtSB <- function(p,mu=.5,sigma=1,nu=1,bd=10,lower.tail=TRUE,log.p=FALSE,regla=.default_rule())
  .backend(regla)$distribuciones$qtSB_v4(p,mu,sigma,nu,bd,lower.tail,log.p)
rtSB <- function(n,mu=.5,sigma=1,nu=1,bd=10) rtSB_v5(n,mu,sigma,nu,bd)
inferenciatSB <- function(fit, regla=.default_rule()) .inference_fit(fit, TRUE, regla)
vcovtSB <- function(fit, regla=.default_rule()) inferenciatSB(fit, regla)$vcov
summarytSB <- function(fit, level=.95, regla=.default_rule()) .wald_table(inferenciatSB(fit,regla), level)

.inference_fit <- function(fit, libre, regla = .default_rule()) {
  expected <- if (libre) "tSB" else "SB"
  if (!inherits(fit, "gamlss") || !identical(fit$family[1L], expected))
    stop("Expected a fitted ", expected, " GAMLSS model.")
  if (!isTRUE(fit$converged)) stop("GAMLSS did not report convergence.")
  params <- if (libre) c("mu", "sigma", "nu") else c("mu", "sigma")
  links <- c("logit", "log", "log")[seq_along(params)]
  X <- b <- vector("list", length(params))
  for (i in seq_along(params)) {
    p <- params[i]
    if (!identical(fit[[paste0(p, ".link")]], links[i]))
      stop("Analytic inference currently supports logit/log/log links only.")
    X[[i]] <- as.matrix(fit[[paste0(p, ".x")]])
    b[[i]] <- stats::coef(fit, what = p)
    if (!length(b[[i]]) || ncol(X[[i]]) != length(b[[i]]) ||
        nrow(X[[i]]) != length(fit$y) || any(!is.finite(b[[i]])) ||
        qr(X[[i]])$rank != ncol(X[[i]]))
      stop("Unsupported or rank-deficient model design: ", p)
    df <- fit[[paste0(p, ".df")]]
    if (!is.null(df) && abs(df - length(b[[i]])) > 1e-7)
      stop("Fixed or penalized parameters are not supported: ", p)
    lp <- fit[[paste0(p, ".lp")]]
    if (is.null(lp) || length(lp) != length(fit$y) ||
        max(abs(drop(X[[i]] %*% b[[i]]) - lp)) > 1e-6)
      stop("Nonzero offsets or nonparametric terms are not supported: ", p)
    names(b[[i]]) <- paste0(p, ":", names(b[[i]]))
  }
  theta <- do.call(c, b)
  if (length(fit$bd) != length(fit$y)) stop("Missing binomial denominators.")
  w <- fit$weights
  if (is.null(w)) w <- rep(1, length(fit$y))
  I <- .backend(regla)$inferencia$vcov_analitica(
    theta = theta, y = fit$y, m = fit$bd, X_mu = X[[1L]],
    X_phi = X[[2L]], X_nu = if (libre) X[[3L]] else NULL,
    tau_fijo = 0, pesos_obs = w)
  if (abs(I$LogLik - as.numeric(stats::logLik(fit))) > 1e-6)
    stop("Likelihood mismatch: verify the quadrature rule used in the fit.")
  I$coefficients <- theta
  I
}
.wald_table <- function(I, level) {
  stopifnot(length(level) == 1L, is.finite(level), level > 0, level < 1)
  b <- I$coefficients; se <- I$EE; z <- b/se
  q <- stats::qnorm((1 + level)/2)
  data.frame(Estimate = b, `Std. Error` = se, `z value` = z,
             `Pr(>|z|)` = 2*stats::pnorm(-abs(z)),
             Lower = b-q*se, Upper = b+q*se, check.names = FALSE)
}
