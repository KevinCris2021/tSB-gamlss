\name{as_tSB}
\alias{as_tSB}
\alias{summary.tSBgamlss_fit}
\alias{vcov.tSBgamlss_fit}
\title{Opt in to analytic observed-information methods}
\description{Add a package-specific S3 class to a fitted GAMLSS model without refitting or replacing GAMLSS methods.}
\usage{
as_tSB(object, regla = NULL)
\method{summary}{tSBgamlss_fit}(object, level = 0.95, digits = 6, ...)
\method{vcov}{tSBgamlss_fit}(object,
  type = c("vcov", "cor", "se", "coef", "all"), robust = FALSE, ...)
}
\arguments{
  \item{object}{A fitted tSB GAMLSS model.}
  \item{regla}{Optional quadrature rule used when fitting tSB; leave NULL for the default.}
  \item{level}{Asymptotic Wald confidence level.}
  \item{digits}{Digits used to display the summary.}
  \item{type}{Requested covariance-related quantity.}
  \item{robust}{Must be FALSE; robust covariance is not implemented.}
  \item{...}{Additional arguments are not supported.}
}
\details{The original GAMLSS class is retained. Only unpenalized parametric models with the supported default links, no fixed parameters and no nonzero offsets are supported by the analytic inference. A positive definite observed information matrix and convergence are required. Wald inference assumes a regular interior solution; boundary cases are not covered.}
\value{The conversion returns the fitted object with an additional class. The summary prints and invisibly returns a Wald table. The covariance method returns the quantity selected by type.}
