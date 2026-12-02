# tSBgamlss

Research software for the t-Simplex Binomial distribution and regression for bounded count data using GAMLSS. Version 0.2.0 is a **proposed release**, based on the tested 0.1.0.9003 development code. The release must not be tagged until final checks pass.

## Installation

From the package source directory (R and an appropriate C++ toolchain required):

```r
install.packages(".", repos = NULL, type = "source")
```

After the proposed release has been published, the intended GitHub installation is:

```r
remotes::install_github("KevinCris2021/tSB-gamlss@v0.2.0")
```

## GAMLSS regression

```r
library(gamlss)
library(tSBgamlss)
fit <- gamlss(cbind(y, n - y) ~ x, family = tSB(), data = datos)
summarytSB(fit)
vcovtSB(fit)
```

Here `datos` contains the count `y`, number of trials `n`, and covariate `x`. The binomial denominators are extracted from the two-column response. No quadrature setup or manual C++ compilation is required at run time. The default cached transformed Gauss-Legendre rule uses 1024 nodes. Standard GAMLSS control options remain available; check convergence and the analytic score, especially for weakly identified shape parameters.

Optional S3 methods, without overriding GAMLSS methods for other families:

```r
fit <- as_tSB(fit)
summary(fit)
vcov(fit)
```

Use `summarytSB()` and `vcovtSB()` or convert the model first. Native GAMLSS summaries of unconverted fits can fall back to QR and should not be used as a substitute for the joint observed-information covariance.

## Distribution functions

```r
dtSB(5, mu = .3, sigma = 1.5, nu = 3, bd = 20)
```

The public d/p/q/r interfaces follow R naming conventions. `bd` is the binomial denominator. `sigma` denotes dispersion (phi), not its square root. The functions support scalar broadcasting and common vector lengths. The mean parameter lies in (0,1); dispersion is positive.

## Scope and limitations

The family and analytic inference currently support logit/log/log links. Analytic inference is for converged regular interior, full-rank parametric models with no fixed parameters, nonzero offsets or penalized terms. Robust covariance and regular Wald inference at a boundary are not implemented. Positive definite observed information is required; no artificial regularization is applied. The old sourceCpp workflow is not supported by this package release; retain the historical repository snapshot for reproducing earlier work.

The public distribution functions accept `nu = 0` and `nu = Inf` for the limiting distributions; regular GAMLSS estimation uses finite positive `nu`. The historical boundary diagnostic functions `dtSB_tau`, `dtSB_eta_tau`, `tSB_tau_moments` and `tSB_tau_information` are retained. A custom quadrature rule used for fitting must also be supplied to analytic inference.

## Validation

The underlying 0.1.0.9003 code passed `R CMD check --no-manual`, including automated distribution tests, and independent installation, GAMLSS integration and registered S3 tests on Windows, R 4.2.3, GAMLSS 5.4-22. These checks do not establish accuracy everywhere in the parameter space. Cross-platform CI and checks of the final release metadata are pending. See NEWS.md for changes and the original repository history for previous versions.

## Citation

Cite the software version used and the associated scientific article separately when available. License: MIT (see LICENSE).
