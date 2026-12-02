crear_familia_directa <- function(M, libre=FALSE) {
  # El denominador se conoce al evaluar la respuesta en gamlss(), no al
  # construir la familia. Se conserva una familia V6 por vector de bd.
  force(M); force(libre)
  fabricar <- if (libre) M$familias$tSB else M$familias$SB
  ultimo_bd <- NULL; ultima_familia <- NULL
  obtener <- function(bd) {
    bd <- as.numeric(bd)
    if (!identical(bd, ultimo_bd)) {
      ultima_familia <<- fabricar(bd)
      ultimo_bd <<- bd
    }
    ultima_familia
  }
  # Plantilla de enlaces, dominios y parametros: sin datos reales todavia.
  family <- fabricar(1)
  family$family <- if (libre) c('tSB','t-Simplex Binomial','Binomial') else
    c('SB','Simplex Binomial','Binomial')
  family$bd_v6 <- NULL
  family$score_v6 <- family$information_v6 <- family$logprob_v6 <- family$rqr_v6 <- NULL
  family$obtener_v6 <- obtener
  family$y.valid <- function(y) is.numeric(y) && is.null(dim(y)) &&
    all(is.finite(y) & y>=0 & y==floor(y))
  family$mu.initial <- expression(mu <- (y+.5)/(bd+1))
  # GAMLSS reasigna el entorno de las derivadas: family y bd son los
  # objetos que existen dentro del propio ajuste. El cache vive en la familia.
  if (libre) {
    # Inicializacion automatica: solo afecta los puntos de partida.
    # El piloto binomial respeta las covariables, offsets y pesos de GAMLSS.
    family$inicio_mu <- function(y, bd, X, offset, pesos) {
      stopifnot(length(y)==length(bd), length(pesos)==length(y),
                all(is.finite(bd) & bd>0),
                all(is.finite(pesos) & pesos>=0), any(pesos>0))
      # Quasibinomial evita el aviso de conteos no enteros con pesos
      # fraccionarios; las ecuaciones del piloto son las binomiales.
      piloto <- tryCatch(stats::glm.fit(x=X, y=y/bd,
        weights=pesos*bd, offset=offset, family=stats::quasibinomial()),
        error=function(e) NULL)
      if (is.null(piloto) || !isTRUE(piloto$converged) ||
          any(!is.finite(piloto$fitted.values))) {
        # Respaldo para el inicio, no para el ajuste definitivo.
        p <- (sum(pesos*y)+0.5)/(sum(pesos*bd)+1)
        p <- rep(p, length(y))
      } else p <- piloto$fitted.values
      # Mantener los valores iniciales dentro del dominio abierto.
      pmin(pmax(p, 1e-6), 1-1e-6)
    }
    family$inicio_sigma <- function(y, bd, mu, pesos) {
      # Comparar dispersiones iniciales a nu=2, sin estimar nu todavia.
      # La rejilla no restringe los estimadores del ajuste posterior.
      grid <- c(1, 2, 4, 8, 16, 32, 64)
      ok <- pesos>0
      f <- obtener(bd)$logprob_v6
      ll <- vapply(grid, function(phi) {
        lp <- f(y, mu, phi, 2)
        sum(pesos[ok]*lp[ok])
      }, numeric(1))
      if (!any(is.finite(ll))) stop('No se pudo inicializar la dispersion tSB.')
      ll[!is.finite(ll)] <- -Inf
      rep(grid[which.max(ll)], length(y))
    }
    # GAMLSS evalua estas expresiones en el entorno del ajuste,
    # donde ya existen mu.X, mu.offset, w, y y bd.
    family$mu.initial <- expression(
      mu <- family$inicio_mu(y, bd, mu.X, mu.offset, w))
    family$sigma.initial <- expression(
      sigma <- family$inicio_sigma(y, bd, mu, w))
    family$nu.initial <- expression(nu <- rep(2, length(y)))
    family$dldm <- function(y,mu,sigma,nu,bd) family$obtener_v6(bd)$score_v6(y,mu,sigma,nu)[,1]
    family$dldd <- function(y,mu,sigma,nu,bd) family$obtener_v6(bd)$score_v6(y,mu,sigma,nu)[,2]
    family$dldv <- function(y,mu,sigma,nu,bd) family$obtener_v6(bd)$score_v6(y,mu,sigma,nu)[,3]
    family$d2ldm2 <- function(y,mu,sigma,nu,bd) -family$obtener_v6(bd)$information_v6(mu,sigma,nu)[1,1,]
    family$d2ldd2 <- function(y,mu,sigma,nu,bd) -family$obtener_v6(bd)$information_v6(mu,sigma,nu)[2,2,]
    family$d2ldv2 <- function(y,mu,sigma,nu,bd) -family$obtener_v6(bd)$information_v6(mu,sigma,nu)[3,3,]
    family$d2ldmdd <- function(y,mu,sigma,nu,bd) -family$obtener_v6(bd)$information_v6(mu,sigma,nu)[1,2,]
    family$d2ldmdv <- function(y,mu,sigma,nu,bd) -family$obtener_v6(bd)$information_v6(mu,sigma,nu)[1,3,]
    family$d2ldddv <- function(y,mu,sigma,nu,bd) -family$obtener_v6(bd)$information_v6(mu,sigma,nu)[2,3,]
    family$G.dev.incr <- function(y,mu,sigma,nu,bd,...) -2*family$obtener_v6(bd)$logprob_v6(y,mu,sigma,nu)
    family$rqres <- expression(family$obtener_v6(bd)$rqr_v6(y,mu,sigma,nu))
    family$mean <- function(bd,mu,sigma,nu) bd*mu
  } else {
    family$dldm <- function(y,mu,sigma,bd) family$obtener_v6(bd)$score_v6(y,mu,sigma)[,1]
    family$dldd <- function(y,mu,sigma,bd) family$obtener_v6(bd)$score_v6(y,mu,sigma)[,2]
    family$d2ldm2 <- function(y,mu,sigma,bd) -family$obtener_v6(bd)$information_v6(mu,sigma)[1,1,]
    family$d2ldd2 <- function(y,mu,sigma,bd) -family$obtener_v6(bd)$information_v6(mu,sigma)[2,2,]
    family$d2ldmdd <- function(y,mu,sigma,bd) -family$obtener_v6(bd)$information_v6(mu,sigma)[1,2,]
    family$G.dev.incr <- function(y,mu,sigma,bd,...) -2*family$obtener_v6(bd)$logprob_v6(y,mu,sigma)
    family$rqres <- expression(family$obtener_v6(bd)$rqr_v6(y,mu,sigma))
    family$mean <- function(bd,mu,sigma) bd*mu
  }
  family
}

