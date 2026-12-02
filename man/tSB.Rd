\name{tSB}
\alias{tSB}
\alias{dtSB}
\alias{ptSB}
\alias{qtSB}
\alias{rtSB}
\alias{vcovtSB}
\alias{summarytSB}
\alias{inferenciatSB}
\alias{tSB_GL_rule}
\title{tSB distribution and GAMLSS family}
\description{Transformed simplex-binomial quadrature, random generation, a GAMLSS family, and observed-information inference.}
\details{Use the family directly with a two-column response of successes and failures. Inference helpers are for unpenalized parametric models using the default links, with no fixed parameters or nonzero offsets. Native GAMLSS covariance methods are not overridden.}
\keyword{distribution}
\examples{
dtSB(5, mu = .3, sigma = 1.5, nu = 3, bd = 20)
ptSB(5, mu = .3, sigma = 1.5, nu = 3, bd = 20)
qtSB(.5, mu = .3, sigma = 1.5, nu = 3, bd = 20)
set.seed(123)
rtSB(5, mu = .3, sigma = 1.5, nu = 3, bd = 20)
}
