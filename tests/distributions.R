library(tSBgamlss)
# Distribution regression checks, including skewed and overdispersed cases.
D <- dtSB; P <- ptSB; Q <- qtSB; R <- rtSB
grid <- expand.grid(m=c(10L, 40L, 100L), mu=c(.01,.3,.8), sigma=c(.1, 1.5, 10), nu=c(0,1.5,Inf))
max_error <- c(mass=0, lower=0, upper=0, mean=0)
for (i in seq_len(nrow(grid))) {
  a <- as.list(grid[i,]); a$bd <- a$m; a$m <- NULL
  k <- 0:a$bd
  p <- do.call(D,c(list(x=k),a))
  F <- do.call(P,c(list(q=k),a))
  S <- do.call(P,c(list(q=k),a,list(lower.tail=FALSE)))
  expected_upper <- rev(cumsum(rev(p)))-p
  e <- c(abs(sum(p)-1),max(abs(F-cumsum(p))),
         max(abs(S-expected_upper)),abs(sum(k*p)/a$bd-a$mu))
  max_error <- pmax(max_error,e)
  u <- c(.001,.1,.5,.9,.999)
  q <- do.call(Q,c(list(p=u),a))
  before <- do.call(P,c(list(q=q-1),a))
  at <- do.call(P,c(list(q=q),a))
  stopifnot(all(is.finite(p)),all(p>=0), all(diff(F)>=-1e-10),
            all(q>=0 & q<=a$bd),all(before < u+1e-10),all(at>=u-1e-10))
}
print(max_error)
stopifnot(all(max_error < 1e-7))
set.seed(42)
s <- R(1000, mu = .3, sigma = 1.5, nu = 3, bd = 20)
stopifnot(length(s)==1000,all(s>=0 & s<=20 & s==floor(s)))
