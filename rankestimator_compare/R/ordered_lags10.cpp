#include <Rcpp.h>
#include <omp.h>
#include <cstddef>
#if !defined(_OPENMP) || defined(__FAST_MATH__)
#error "Ordered lag kernel requires OpenMP and IEEE summation order"
#endif

// One traversal of a column for all ten lags. Each independent sum still
// accumulates from t = lag to n-1, without reassociation or FMA contraction.
// [[Rcpp::export]]
SEXP ordered_lags10(SEXP y, SEXP means, SEXP xi) {
    const int n = Rf_nrows(y), d = Rf_ncols(y);
    if (!Rf_isReal(y) || !Rf_isReal(means) || !Rf_isReal(xi) ||
        n < 11 || Rf_xlength(means)!=d || Rf_xlength(xi)!=n)
        Rcpp::stop("Invalid lag input dimensions or type");
    const double* data = REAL(y);
    const double* mu = REAL(means);
    const double* x = REAL(xi);
    Rcpp::List result(10);
    double* dst[10];
    for (int k=0; k<10; ++k) {
        Rcpp::NumericVector next(Rcpp::no_init(d));
        dst[k]=next.begin();
        result[k]=next;
    }
    #pragma omp parallel for num_threads(4) schedule(static)
    for (int j=0; j<d; ++j) {
        const double* col = data + static_cast<std::ptrdiff_t>(j)*n;
        double sums[10] = {};
        for (int t=1; t<10; ++t) {
            const double v=col[t]-mu[j];
            for (int k=0; k<t; ++k)
                sums[k] += v*x[t-k-1];
        }
        for (int t=10; t<n; ++t) {
            const double v=col[t]-mu[j];
            #pragma omp simd
            for (int k=0; k<10; ++k)
                sums[k] += v*x[t-k-1];
        }
        for (int k=0; k<10; ++k)
            dst[k][j] = sums[k]/(n-k-1);
    }
    return result;
}
