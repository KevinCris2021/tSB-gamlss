library(tSBgamlss)
r <- tSB_GL_rule(256L)
eta <- c(-Inf,-40,-35,-2,0,2,35,40,Inf)
m <- 30L; mu <- .35; phi <- 1.5; z <- 5L
M <- tSB_tau_moments(z,m,mu,phi,eta,regla=r)
stopifnot(identical(M$region,c(rep("SB",3),rep("tSB",3),rep("tSB0",3))),
          all(M$score_eta_tau[M$region!="tSB"]==0))
nu <- ifelse(eta<=-35,Inf,ifelse(eta>=35,0,exp(-eta)))
stopifnot(max(abs(M$log_prob-dtSB(z,mu,phi,nu,m,log=TRUE,regla=r)))<1e-10,
          max(abs(dtSB_tau(z,mu,phi,c(0,.5,1),m,regla=r)-
                  dtSB(z,mu,phi,c(Inf,1,0),m,regla=r)))<1e-10,
          identical(dtSB_eta_tau(c(-1,31),mu,phi,0,m,regla=r),c(0,0)))
I <- tSB_tau_information(m,mu,phi,eta,regla=r)
stopifnot(max(abs(I$mass-1))<1e-6,max(abs(I$expected_score))<1e-5,
          all(I$information[3,3,M$region!="tSB"]==0))
for (i in seq_along(eta)) {
  a <- tSB_tau_moments(0:m,m,mu,phi,eta[i],regla=r)
  S <- as.matrix(a[,2:4]); p <- exp(a$log_prob)
  stopifnot(max(abs(I$information[,,i]-crossprod(S,S*p)))<1e-8)
}
h <- 1e-5
num <- (dtSB_eta_tau(z,mu,phi,c(-2,0,2)+h,m,TRUE,r)-
        dtSB_eta_tau(z,mu,phi,c(-2,0,2)-h,m,TRUE,r))/(2*h)
stopifnot(max(abs(num-M$score_eta_tau[4:6]))<1e-6)
cat("Historical boundary API: OK\n")
