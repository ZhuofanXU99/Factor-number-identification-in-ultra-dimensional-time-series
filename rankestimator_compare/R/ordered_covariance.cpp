#include <Rcpp.h>
// Compiled with -ffp-contract=off: preserve the upstream R subtraction,
// multiplication, addition order, including separate rounding of each step.
// [[Rcpp::export]]
Rcpp::NumericVector ordered_covariance(Rcpp::NumericMatrix y,
                                      Rcpp::NumericVector ym,
                                      Rcpp::NumericVector xc, int k) {
  const int n = y.nrow(), d = y.ncol();
  Rcpp::NumericVector ans(d);
  for (int j=0; j<d; ++j) {
    double total = 0.0;
    for (int t=k; t<n; ++t) {
      const double centered = y(t,j) - ym[j];
      const double product = centered * xc[t-k];
      total = total + product;
    }
    ans[j] = total / (n-k);
  }
  return ans;
}
