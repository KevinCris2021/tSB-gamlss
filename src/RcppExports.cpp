// Rcpp registration wrappers for the validated kernel.
// Can be regenerated with Rcpp::compileAttributes().
#include <Rcpp.h>
#include <R_ext/Rdynload.h>
using namespace Rcpp;

Rcpp::List tsb_moments_v2_cpp(Rcpp::NumericVector y, Rcpp::NumericVector m, Rcpp::NumericVector mu, Rcpp::NumericVector phi, Rcpp::NumericVector tau, Rcpp::NumericVector nodes, Rcpp::NumericVector weights, bool derivatives);
RcppExport SEXP _tSBgamlss_tsb_moments_v2_cpp(SEXP ySEXP, SEXP mSEXP, SEXP muSEXP, SEXP phiSEXP, SEXP tauSEXP, SEXP nodesSEXP, SEXP weightsSEXP, SEXP derivativesSEXP) {
BEGIN_RCPP
    Rcpp::RObject result;
    Rcpp::RNGScope scope;
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type y(ySEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type m(mSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type mu(muSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type phi(phiSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type tau(tauSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type nodes(nodesSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type weights(weightsSEXP);
    Rcpp::traits::input_parameter< bool >::type derivatives(derivativesSEXP);
    result = Rcpp::wrap(tsb_moments_v2_cpp(y, m, mu, phi, tau, nodes, weights, derivatives));
    return result;
END_RCPP
}

Rcpp::List tsb_information_v2_cpp(Rcpp::NumericVector m, Rcpp::NumericVector mu, Rcpp::NumericVector phi, Rcpp::NumericVector tau, Rcpp::NumericVector nodes, Rcpp::NumericVector weights, bool check_hessian);
RcppExport SEXP _tSBgamlss_tsb_information_v2_cpp(SEXP mSEXP, SEXP muSEXP, SEXP phiSEXP, SEXP tauSEXP, SEXP nodesSEXP, SEXP weightsSEXP, SEXP check_hessianSEXP) {
BEGIN_RCPP
    Rcpp::RObject result;
    Rcpp::RNGScope scope;
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type m(mSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type mu(muSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type phi(phiSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type tau(tauSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type nodes(nodesSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type weights(weightsSEXP);
    Rcpp::traits::input_parameter< bool >::type check_hessian(check_hessianSEXP);
    result = Rcpp::wrap(tsb_information_v2_cpp(m, mu, phi, tau, nodes, weights, check_hessian));
    return result;
END_RCPP
}

Rcpp::NumericVector tsb_cdf_v4_cpp(Rcpp::NumericVector q, Rcpp::NumericVector m, Rcpp::NumericVector mu, Rcpp::NumericVector phi, Rcpp::NumericVector tau, Rcpp::NumericVector nodes, Rcpp::NumericVector weights, bool lower_tail, bool log_p);
RcppExport SEXP _tSBgamlss_tsb_cdf_v4_cpp(SEXP qSEXP, SEXP mSEXP, SEXP muSEXP, SEXP phiSEXP, SEXP tauSEXP, SEXP nodesSEXP, SEXP weightsSEXP, SEXP lower_tailSEXP, SEXP log_pSEXP) {
BEGIN_RCPP
    Rcpp::RObject result;
    Rcpp::RNGScope scope;
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type q(qSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type m(mSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type mu(muSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type phi(phiSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type tau(tauSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type nodes(nodesSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type weights(weightsSEXP);
    Rcpp::traits::input_parameter< bool >::type lower_tail(lower_tailSEXP);
    Rcpp::traits::input_parameter< bool >::type log_p(log_pSEXP);
    result = Rcpp::wrap(tsb_cdf_v4_cpp(q, m, mu, phi, tau, nodes, weights, lower_tail, log_p));
    return result;
END_RCPP
}

Rcpp::NumericVector tsb_quantile_v4_cpp(Rcpp::NumericVector p, Rcpp::NumericVector m, Rcpp::NumericVector mu, Rcpp::NumericVector phi, Rcpp::NumericVector tau, Rcpp::NumericVector nodes, Rcpp::NumericVector weights, bool lower_tail, bool log_p);
RcppExport SEXP _tSBgamlss_tsb_quantile_v4_cpp(SEXP pSEXP, SEXP mSEXP, SEXP muSEXP, SEXP phiSEXP, SEXP tauSEXP, SEXP nodesSEXP, SEXP weightsSEXP, SEXP lower_tailSEXP, SEXP log_pSEXP) {
BEGIN_RCPP
    Rcpp::RObject result;
    Rcpp::RNGScope scope;
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type p(pSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type m(mSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type mu(muSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type phi(phiSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type tau(tauSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type nodes(nodesSEXP);
    Rcpp::traits::input_parameter< Rcpp::NumericVector >::type weights(weightsSEXP);
    Rcpp::traits::input_parameter< bool >::type lower_tail(lower_tailSEXP);
    Rcpp::traits::input_parameter< bool >::type log_p(log_pSEXP);
    result = Rcpp::wrap(tsb_quantile_v4_cpp(p, m, mu, phi, tau, nodes, weights, lower_tail, log_p));
    return result;
END_RCPP
}

static const R_CallMethodDef CallEntries[] = {
    {"_tSBgamlss_tsb_moments_v2_cpp", (DL_FUNC) &_tSBgamlss_tsb_moments_v2_cpp, 8},
    {"_tSBgamlss_tsb_information_v2_cpp", (DL_FUNC) &_tSBgamlss_tsb_information_v2_cpp, 7},
    {"_tSBgamlss_tsb_cdf_v4_cpp", (DL_FUNC) &_tSBgamlss_tsb_cdf_v4_cpp, 9},
    {"_tSBgamlss_tsb_quantile_v4_cpp", (DL_FUNC) &_tSBgamlss_tsb_quantile_v4_cpp, 9},
    {NULL, NULL, 0}
};
RcppExport void R_init_tSBgamlss(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
