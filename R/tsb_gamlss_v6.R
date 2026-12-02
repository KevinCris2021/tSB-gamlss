# Experimental GAMLSS families, backed by the validated V4 C++ core.
# Fit count response y (not cbind) with explicit, row-aligned bd.
# No changes to published packages or GAMLSS internals.
crear_familias_v6 <- function(core, regla) {
  stopifnot(is.environment(core), is.function(core$tsb_moments_v2_cpp),
            is.function(core$tsb_information_v2_cpp))
  D <- crear_distribuciones_v4(core, regla)
  nodes <- regla$nodes; weights <- regla$weights
  crear <- function(bd, nu_fijo = Inf, libre = FALSE) {
    stopifnot(is.numeric(bd), length(bd)>0L,
              all(is.finite(bd) & bd>0 & bd==floor(bd)),
              is.logical(libre), length(libre)==1L, !is.na(libre))
    if (!libre) stopifnot(length(nu_fijo)==1L, !is.na(nu_fijo), nu_fijo>=0)
    bd <- as.numeric(bd); N <- length(bd)
    # Explicit broadcasting; never recycle a mismatched data vector.
    expand <- function(x) {
      if (!length(x) %in% c(1L,N)) stop('Parameter length must be 1 or length(bd).')
      rep_len(as.numeric(x), N)
    }
    args <- function(mu,sigma,nu) {
      mu <- expand(mu); sigma <- expand(sigma)
      nu <- expand(if (libre) nu else nu_fijo)
      stopifnot(all(is.finite(mu)&mu>0&mu<1),all(is.finite(sigma)&sigma>0),
                all(!is.na(nu)&nu>=0))
      if (libre) stopifnot(all(is.finite(nu)&nu>0))
      list(mu=mu,phi=sigma,tau=1/(1+nu))
    }
    valid_y <- function(y) is.numeric(y) && is.null(dim(y)) && length(y)==N &&
      all(is.finite(y)&y>=0&y<=bd&y==floor(y))
    # Two one-entry caches: scores and information have different dependencies.
    # This avoids redoing the support sum for each diagonal/cross component.
    key_s <- key_i <- val_s <- val_i <- NULL
    score <- function(y,mu,sigma,nu=nu_fijo) {
      stopifnot(valid_y(y))
      a <- args(mu,sigma,nu)
      key <- c(list(y=as.numeric(y)),a)
      if (!identical(key,key_s)) {
        res <- core$tsb_moments_v2_cpp(key$y,bd,a$mu,a$phi,a$tau,nodes,weights,TRUE)
        J <- cbind(1/(a$mu*(1-a$mu)),1/a$phi,-a$tau^2)
        val_s <<- res$score*J
        key_s <<- key
      }
      val_s
    }
    info <- function(mu,sigma,nu=nu_fijo) {
      a <- args(mu,sigma,nu)
      if (!identical(a,key_i)) {
        res <- core$tsb_information_v2_cpp(bd,a$mu,a$phi,a$tau,nodes,weights,FALSE)
        J <- cbind(1/(a$mu*(1-a$mu)),1/a$phi,-a$tau^2)
        I <- res$information
        for (j in 1:3) for (k in 1:3) I[j,k,] <- I[j,k,]*J[,j]*J[,k]
        val_i <<- I
        key_i <<- a
      }
      val_i
    }
    lp <- function(y,mu,sigma,nu=nu_fijo) {
      stopifnot(valid_y(y))
      a <- args(mu,sigma,nu)
      core$tsb_moments_v2_cpp(as.numeric(y),bd,a$mu,a$phi,a$tau,nodes,weights,FALSE)$log_prob
    }
    # Stable randomized quantile residual: interpolate in both tails in log scale.
    logadd <- function(a,b) {
      h <- pmax(a,b); out <- h
      ok <- is.finite(h)
      out[ok] <- h[ok]+log1p(exp(pmin(a[ok],b[ok])-h[ok]))
      out
    }
    rqr <- function(y,mu,sigma,nu=nu_fijo) {
      stopifnot(valid_y(y))
      a <- args(mu,sigma,nu)
      nu <- if(libre) expand(nu) else nu_fijo
      U <- runif(N)
      P <- function(q,lower) D$ptSB_v4(q,a$mu,a$phi,nu,bd,lower.tail=lower,log.p=TRUE)
      lo <- logadd(log1p(-U)+P(y-1,TRUE),log(U)+P(y,TRUE))
      hi <- logadd(log1p(-U)+P(y-1,FALSE),log(U)+P(y,FALSE))
      out <- numeric(N); k <- lo<=hi
      out[k] <- qnorm(lo[k],log.p=TRUE)
      out[!k] <- qnorm(hi[!k],lower.tail=FALSE,log.p=TRUE)
      out
    }
    ml <- stats::make.link('logit'); sl <- stats::make.link('log'); vl <- stats::make.link('log')
    nm <- if(libre) 'tSBv6' else if(is.infinite(nu_fijo)) 'SBv6' else 'tSBfixedv6'
    # GAMLSS evaluates the BODY of G.dev.incr and rqres in its fit environment.
    # Refer to family$... there; the same expressions work through the local
    # family binding when called directly. GAMLSS also resets the derivative
    # closures' environments using formals<-; their bodies must dispatch via
    # family$score_v6 / family$information_v6, not local helper names.
    # See gamlss/R/gamlss-5.R.
    family <- list(family=c(nm,'Experimental simplex-binomial mixture V6'),
      parameters=if(libre) list(mu=TRUE,sigma=TRUE,nu=TRUE) else list(mu=TRUE,sigma=TRUE),
      nopar=if(libre) 3L else 2L, type='Discrete',
      mu.link='logit',sigma.link='log',
      mu.linkfun=ml$linkfun,mu.linkinv=ml$linkinv,mu.dr=ml$mu.eta,
      sigma.linkfun=sl$linkfun,sigma.linkinv=sl$linkinv,sigma.dr=sl$mu.eta,
      mu.valid=function(mu) all(is.finite(mu)&mu>0&mu<1),
      sigma.valid=function(sigma) all(is.finite(sigma)&sigma>0),
      y.valid=valid_y, bd_v6=bd, nu_fijo_v6=nu_fijo,
      mu.initial=expression(mu <- (y+.5)/(family$bd_v6+1)),
      sigma.initial=expression(sigma <- rep(1,length(y))),
      logprob_v6=lp, rqr_v6=rqr, score_v6=score, information_v6=info,
      mean=function(mu,sigma,bd=family$bd_v6) bd*mu)
    if(libre) {
      family$nu.link <- 'log'; family$nu.linkfun <- vl$linkfun
      family$nu.linkinv <- vl$linkinv; family$nu.dr <- vl$mu.eta
      family$nu.valid <- function(nu) all(is.finite(nu)&nu>0)
      family$nu.initial <- expression(nu <- rep(1,length(y)))
      family$dldm <- function(y,mu,sigma,nu) family$score_v6(y,mu,sigma,nu)[,1]
      family$dldd <- function(y,mu,sigma,nu) family$score_v6(y,mu,sigma,nu)[,2]
      family$dldv <- function(y,mu,sigma,nu) family$score_v6(y,mu,sigma,nu)[,3]
      family$d2ldm2 <- function(y,mu,sigma,nu) -family$information_v6(mu,sigma,nu)[1,1,]
      family$d2ldd2 <- function(y,mu,sigma,nu) -family$information_v6(mu,sigma,nu)[2,2,]
      family$d2ldv2 <- function(y,mu,sigma,nu) -family$information_v6(mu,sigma,nu)[3,3,]
      family$d2ldmdd <- function(y,mu,sigma,nu) -family$information_v6(mu,sigma,nu)[1,2,]
      family$d2ldmdv <- function(y,mu,sigma,nu) -family$information_v6(mu,sigma,nu)[1,3,]
      family$d2ldddv <- function(y,mu,sigma,nu) -family$information_v6(mu,sigma,nu)[2,3,]
      family$G.dev.incr <- function(y,mu,sigma,nu,...) -2*family$logprob_v6(y,mu,sigma,nu)
      family$rqres <- expression(family$rqr_v6(y,mu,sigma,nu))
    } else {
      family$dldm <- function(y,mu,sigma) family$score_v6(y,mu,sigma)[,1]
      family$dldd <- function(y,mu,sigma) family$score_v6(y,mu,sigma)[,2]
      family$d2ldm2 <- function(y,mu,sigma) -family$information_v6(mu,sigma)[1,1,]
      family$d2ldd2 <- function(y,mu,sigma) -family$information_v6(mu,sigma)[2,2,]
      family$d2ldmdd <- function(y,mu,sigma) -family$information_v6(mu,sigma)[1,2,]
      family$G.dev.incr <- function(y,mu,sigma,...) -2*family$logprob_v6(y,mu,sigma)
      family$rqres <- expression(family$rqr_v6(y,mu,sigma))
    }
    class(family) <- c('gamlss.family','family')
    family
  }
  list(SB=function(bd) crear(bd,Inf,FALSE),
       tSB=function(bd) crear(bd,libre=TRUE),
       tSB_fijo=function(bd,nu) crear(bd,nu,FALSE))
}
