\name{tSB_tau}
\alias{dtSB_tau}
\alias{dtSB_eta_tau}
\alias{tSB_tau_moments}
\alias{tSB_tau_information}
\title{Historical piecewise shape-boundary interfaces}
\description{Evaluate the t-Simplex Binomial model in the bounded shape parameterization, including the SB and tSB0 limits, using transformed quadrature.}
\usage{
dtSB_tau(x, mu, sigma, tau, bd, log = FALSE,
  regla = .default_rule(), umbral = 35)
dtSB_eta_tau(x, mu, sigma, eta_tau, bd, log = FALSE,
  regla = .default_rule(), umbral = 35)
tSB_tau_moments(z, m, mu, phi, eta_tau,
  regla = .default_rule(), umbral = 35)
tSB_tau_information(m, mu, phi, eta_tau,
  regla = .default_rule(), umbral = 35, tolerancia_masa = 1e-6)
}
\arguments{
\item{x,z}{Counts; z must be on the integer support.}
\item{mu}{Mean parameter in (0,1).}
\item{sigma,phi}{Positive dispersion parameter.}
\item{tau}{Bounded shape parameter in [0,1].}
\item{eta_tau}{Logit of tau, equal to minus log(nu); infinite endpoints allowed.}
\item{bd,m}{Positive integer binomial trial counts.}
\item{log}{Return log probabilities if TRUE.}
\item{regla}{Optional quadrature rule, by default cached GL1024. Explicit historical GL rules are accepted.}
\item{umbral}{Positive finite switching threshold on the eta_tau scale.}
\item{tolerancia_masa}{Maximum absolute normalization error accepted for information calculations.}
}
\details{The historical piecewise convention is preserved: eta_tau at or below minus umbral uses SB; eta_tau at or above umbral uses tSB0. The score in the shape predictor is zero in those regions. Within the interior the score is transformed using d tau / d eta_tau = tau (1-tau). These are separate diagnostic functions, not a GAMLSS family or a regular boundary-inference method. The new default quadrature is GL1024, instead of the historical GL64. Quadrature accuracy depends on the parameters and the rule.}
\value{The mass functions return a numeric vector. The moments function returns a data frame containing log probabilities, three predictor scores and the region. The information function returns a list with the 3 by 3 by n expected information array, an n by 3 expected score matrix and a probability mass vector.}
\examples{
r <- tSB_GL_rule(128L)
dtSB_tau(5, .3, 1.5, c(0, .5, 1), 20, regla = r)
tSB_tau_moments(5, 20, .3, 1.5, c(-Inf, 0, Inf), regla = r)
}
