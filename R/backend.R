tSB_GL_rule <- function(K = 64L) {
  if (!is.numeric(K) || length(K) != 1L || !is.finite(K) ||
      K != floor(K) || K < 8L)
    stop("K must be an integer >= 8.", call. = FALSE)
  K <- as.integer(K)
  j <- seq_len(K - 1L)
  e <- j/sqrt(4*j^2-1)
  J <- matrix(0, K, K)
  J[cbind(j,j+1L)] <- e
  J[cbind(j+1L,j)] <- e
  des <- eigen(J, symmetric = TRUE)
  u <- (des$values+1)/2
  w <- des$vectors[1L,]^2
  ind <- order(u)
  list(nodes = as.numeric(u[ind]), weights = as.numeric(w[ind]))
}

.tSB_rule <- function(regla) {
  if (!is.list(regla) || !all(c("nodes","weights") %in% names(regla)) ||
      !is.numeric(regla$nodes) || !is.numeric(regla$weights) ||
      length(regla$nodes) < 2L || length(regla$nodes)!=length(regla$weights) ||
      any(!is.finite(regla$nodes) | regla$nodes<=0 | regla$nodes>=1) ||
      any(!is.finite(regla$weights) | regla$weights<=0) ||
      abs(sum(regla$weights)-1) > 1e-8)
    stop("Invalid Gauss-Legendre rule.", call. = FALSE)
  regla
}


.default_rule <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) cached <<- tSB_GL_rule(1024L)
    cached
  }
})

.backend <- function(regla = .default_rule()) {
  regla <- .tSB_rule(regla)
  core <- environment(.backend)
  list(distribuciones = crear_distribuciones_v4(core, regla),
       familias = crear_familias_v6(core, regla),
       inferencia = crear_inferencia_v7(core, regla))
}
