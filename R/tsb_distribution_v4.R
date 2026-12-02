# Experimental SB/tSB distribution functions. No published functions replaced.
# Use a private compiled environment; the caller supplies the Gauss-Legendre rule.
crear_distribuciones_v4 <- function(core, regla) {
  stopifnot(is.environment(core), is.list(regla),
            is.function(core$tsb_moments_v2_cpp),
            is.function(core$tsb_cdf_v4_cpp), is.function(core$tsb_quantile_v4_cpp))
  # Explicit scalar broadcasting; no partial recycling of vectors.
  argumentos <- function(x, mu, sigma, nu, bd) {
    a <- list(x=x, mu=mu, phi=sigma, nu=nu, m=bd)
    N <- max(lengths(a))
    if (any(lengths(a)==0L)) stop("Empty argument.")
    if (any(!lengths(a) %in% c(1L,N))) stop("Lengths must be 1 or the common length.")
    a <- lapply(a, function(z) rep_len(as.numeric(z), N))
    stopifnot(all(is.finite(a$mu) & a$mu>0 & a$mu<1),
              all(is.finite(a$phi) & a$phi>0), all(a$nu>=0),
              all(is.finite(a$m) & a$m>=0 & a$m==floor(a$m)))
    a$tau <- 1/(1+a$nu)
    a
  }
  dt <- function(x, mu=.5, sigma=1, nu=1, bd=10, log=FALSE) {
    a <- argumentos(x,mu,sigma,nu,bd)
    lp <- rep(-Inf,length(a$x)); lp[is.na(a$x)] <- NA_real_
    ok <- which(is.finite(a$x)&a$x>=0&a$x<=a$m&a$x==floor(a$x))
    if(length(ok)) {
      lp[ok] <- core$tsb_moments_v2_cpp(a$x[ok],a$m[ok],a$mu[ok],a$phi[ok],a$tau[ok],
                                      regla$nodes,regla$weights,FALSE)$log_prob
    }
    # Degenerate size: theoretical PMF is exactly 1 at zero.
    lp[which(a$m==0&a$x==0)] <- 0
    if(log) lp else exp(lp)
  }
  pt <- function(q, mu=.5, sigma=1, nu=1, bd=10, lower.tail=TRUE, log.p=FALSE) {
    a <- argumentos(q,mu,sigma,nu,bd)
    core$tsb_cdf_v4_cpp(a$x,a$m,a$mu,a$phi,a$tau,regla$nodes,regla$weights,lower.tail,log.p)
  }
  qt <- function(p, mu=.5, sigma=1, nu=1, bd=10, lower.tail=TRUE, log.p=FALSE) {
    a <- argumentos(p,mu,sigma,nu,bd)
    core$tsb_quantile_v4_cpp(a$x,a$m,a$mu,a$phi,a$tau,regla$nodes,regla$weights,lower.tail,log.p)
  }
  list(dtSB_v4=dt, ptSB_v4=pt, qtSB_v4=qt,
       dSB_v4=function(x,mu=.5,sigma=1,bd=10,log=FALSE) dt(x,mu,sigma,Inf,bd,log),
       pSB_v4=function(q,mu=.5,sigma=1,bd=10,lower.tail=TRUE,log.p=FALSE) pt(q,mu,sigma,Inf,bd,lower.tail,log.p),
       qSB_v4=function(p,mu=.5,sigma=1,bd=10,lower.tail=TRUE,log.p=FALSE) qt(p,mu,sigma,Inf,bd,lower.tail,log.p))
}
