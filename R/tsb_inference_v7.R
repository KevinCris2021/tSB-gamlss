# V7: analytic observed information for the validated logit/log/log links.
# The factory binds the compiled core and quadrature rule; no global objects.
crear_inferencia_v7 <- function(core, regla) {
  stopifnot(is.environment(core), is.function(core$tsb_moments_v2_cpp))
  core6 <- core$tsb_moments_v2_cpp
  GL6 <- regla

  evaluar_regresion_v7 <- function(theta, y, m, X_mu, X_phi, X_nu = NULL,
                                   tau_fijo = 0, pesos_obs = rep(1, length(y)),
                                   regla = GL6, derivadas = TRUE) {
    n <- length(y)
    X_mu <- as.matrix(X_mu); X_phi <- as.matrix(X_phi)
    forma_libre <- !is.null(X_nu)
    disenos <- list(X_mu, X_phi)
    if (forma_libre) {
      X_nu <- as.matrix(X_nu)
      disenos[[3]] <- X_nu
    }
    dimensiones <- vapply(disenos, ncol, integer(1))
    stopifnot(n > 0L, all(vapply(disenos, nrow, integer(1)) == n),
              all(dimensiones > 0), length(theta) == sum(dimensiones),
              length(m) %in% c(1L, n), length(pesos_obs) == n,
              all(is.finite(pesos_obs)), all(pesos_obs >= 0), all(is.finite(theta)))
    indices <- split(seq_along(theta), rep(seq_along(dimensiones), dimensiones))
    eta <- drop(X_mu %*% theta[indices[[1]]])
    alpha <- drop(X_phi %*% theta[indices[[2]]])
    mu <- plogis(eta); phi <- exp(alpha)
    if (forma_libre) {
      delta <- drop(X_nu %*% theta[indices[[3]]])
      tau <- plogis(-delta)
      stopifnot(all(tau > 0 & tau < 1))
    } else {
      stopifnot(length(tau_fijo) == 1L, is.finite(tau_fijo), tau_fijo >= 0, tau_fijo <= 1)
      tau <- rep(tau_fijo, n)
    }
    res <- core6(y, m, mu, phi, tau, regla$nodes, regla$weights, derivatives = derivadas)
    ll <- sum(pesos_obs * res$log_prob)
    if (!derivadas) return(-ll)
    B <- disenos
    if (forma_libre) {
      d_tau <- -tau * (1 - tau)
      d2_tau <- tau * (1 - tau) * (1 - 2 * tau)
      B[[3]] <- X_nu * d_tau
    }
    p <- length(theta); S <- numeric(p); H <- matrix(0, p, p)
    for (a in seq_along(B)) {
      S[indices[[a]]] <- drop(crossprod(B[[a]], pesos_obs * res$score[, a]))
      for (b in seq.int(a, length(B))) {
        H_ab <- crossprod(B[[a]], B[[b]] * (pesos_obs * res$hessian[a, b, ]))
        H[indices[[a]], indices[[b]]] <- H_ab
        H[indices[[b]], indices[[a]]] <- t(H_ab)
      }
    }
    if (forma_libre) {
      correccion <- crossprod(X_nu, X_nu * (pesos_obs * res$score[, 3] * d2_tau))
      H[indices[[3]], indices[[3]]] <- H[indices[[3]], indices[[3]]] + correccion
    }
    H <- (H + t(H)) / 2
    I_obs <- -H
    valores_propios <- eigen(I_obs, symmetric = TRUE, only.values = TRUE)$values
    list(LogLik = ll, Score = S, Hessiana = H, Informacion = I_obs,
         Gradiente = max(abs(S)), Valores_propios = valores_propios,
         Lambda_minimo = min(valores_propios))
  }

  vcov_analitica_v7 <- function(theta, ...) {
    res <- evaluar_regresion_v7(theta = theta, ..., derivadas = TRUE)
    if (res$Lambda_minimo <= 0) stop('The observed information matrix is not positive definite.')
    V <- chol2inv(chol(res$Informacion)); EE <- sqrt(diag(V))
    if (!is.null(names(theta))) {
      dimnames(V) <- list(names(theta), names(theta)); names(EE) <- names(theta)
    }
    list(LogLik = res$LogLik, Score = res$Score, Hessiana = res$Hessiana,
         Informacion = res$Informacion, vcov = V, EE = EE, Gradiente = res$Gradiente,
         Lambda_minimo = res$Lambda_minimo,
         Condicion = max(res$Valores_propios) / min(res$Valores_propios))
  }
  list(evaluar_regresion = evaluar_regresion_v7, vcov_analitica = vcov_analitica_v7)
}
