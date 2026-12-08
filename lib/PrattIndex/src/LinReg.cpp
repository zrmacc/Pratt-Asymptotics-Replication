// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>

//' Ordinary Least Squares
//' @param y n x 1 numeric vector.
//' @param X n x p numeric matrix.
//' @return List with \code{beta}, \code{resid_var}, \code{var_beta}.
// [[Rcpp::export]]
SEXP FitOLS(const arma::colvec& y, const arma::mat& X) {
  const arma::uword n = y.n_elem;
  const arma::uword p = X.n_cols;
  if (X.n_rows != n) {
    Rcpp::stop("Response and design matrix must have the same number of rows.");
  }
  if (n <= p) {
    Rcpp::stop("OLS requires more observations than fitted coefficients.");
  }
  if (!X.is_finite() || !y.is_finite()) {
    Rcpp::stop("OLS inputs must contain only finite values.");
  }
  const arma::mat A = X.t() * X;
  arma::vec beta;
  const bool solved = arma::solve(
    beta,
    A,
    X.t() * y,
    arma::solve_opts::likely_sympd + arma::solve_opts::no_approx
  );
  if (!solved) {
    Rcpp::stop("OLS design matrix is rank deficient or numerically singular.");
  }
  const arma::vec eps = y - X * beta;
  const double resid_var = arma::as_scalar(eps.t() * eps / double(n - p));
  arma::mat Ainv;
  if (!arma::inv_sympd(Ainv, A)) Ainv = arma::pinv(A);
  return Rcpp::List::create(
    Rcpp::Named("beta") = beta,
    Rcpp::Named("resid_var") = resid_var,
    Rcpp::Named("var_beta") = resid_var * Ainv
  );
}
