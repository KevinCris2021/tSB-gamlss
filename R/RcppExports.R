# Registered native routines (internal; no sourceCpp at runtime).
tsb_moments_v2_cpp <- function(y, m, mu, phi, tau, nodes, weights, derivatives = TRUE) {
  .Call("_tSBgamlss_tsb_moments_v2_cpp", y, m, mu, phi, tau, nodes, weights, derivatives, PACKAGE = "tSBgamlss")
}

tsb_information_v2_cpp <- function(m, mu, phi, tau, nodes, weights, check_hessian = TRUE) {
  .Call("_tSBgamlss_tsb_information_v2_cpp", m, mu, phi, tau, nodes, weights, check_hessian, PACKAGE = "tSBgamlss")
}

tsb_cdf_v4_cpp <- function(q, m, mu, phi, tau, nodes, weights, lower_tail = TRUE, log_p = FALSE) {
  .Call("_tSBgamlss_tsb_cdf_v4_cpp", q, m, mu, phi, tau, nodes, weights, lower_tail, log_p, PACKAGE = "tSBgamlss")
}

tsb_quantile_v4_cpp <- function(p, m, mu, phi, tau, nodes, weights, lower_tail = TRUE, log_p = FALSE) {
  .Call("_tSBgamlss_tsb_quantile_v4_cpp", p, m, mu, phi, tau, nodes, weights, lower_tail, log_p, PACKAGE = "tSBgamlss")
}

