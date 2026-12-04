#include <Rcpp.h>
#include <cblas.h>

// [[Rcpp::export]]
int set_blas_threads(int threads) {
    int previous = openblas_get_num_threads();
    openblas_set_num_threads(threads);
    return previous;
}
