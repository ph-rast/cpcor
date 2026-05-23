#' Compute sequential partial correlations from a correlation matrix
#'
#' @description
#' Decomposes a \eqn{p \times p} correlation matrix into \eqn{m = p(p-1)/2}
#' sequential (Cholesky) partial correlations
#' \eqn{\rho_{jk|1:(j-1)}},  \eqn{1 \le j < k \le p}.
#' Under this parameterization the determinant factorises as
#' \deqn{\det(R) = \prod_{k=2}^{p} \prod_{j=1}^{k-1}
#'   \bigl(1 - \rho_{jk|1:(j-1)}^2\bigr).}
#'
#' @param R A \eqn{p \times p} symmetric positive-definite correlation matrix.
#' @param order Integer vector of length \eqn{p}. Variable ordering for the
#'   sequential conditioning. Defaults to `seq_len(p)`.
#'
#' @return A \eqn{p \times p} matrix. Entry `[j, k]` (with `j < k`) holds
#'   \eqn{\rho_{jk|1:(j-1)}}; the lower triangle mirrors the upper triangle;
#'   the diagonal is zero.
#'
#' @references
#' Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
#' correlation matrices based on vines and extended onion method.
#' *Journal of Multivariate Analysis*, 100(9), 1989-2001.
#'
#' Pinheiro, J. C., & Bates, D. M. (1996). Unconstrained parametrizations for
#' variance-covariance matrices. *Statistics and Computing*, 6(3), 289-296.
#'
#' @examples
#' R <- matrix(c(1, .5, .3, .5, 1, .4, .3, .4, 1), 3, 3)
#' seq_pcor(R)
#'
#' # Determinant factorises as product of (1 - rho^2) terms
#' pc <- seq_pcor(R)
#' prod(1 - pc[upper.tri(pc)]^2)  # equals det(R)
#' det(R)
#'
#' @export
seq_pcor <- function(R, order = seq_len(nrow(R))) {
  p <- nrow(R)
  if (!isSymmetric(R, tol = 1e-8))
    stop("'R' must be a symmetric matrix.")
  if (length(order) != p || !setequal(order, seq_len(p)))
    stop("'order' must be a permutation of 1:nrow(R).")

  R   <- R[order, order]
  nms <- rownames(R)

  pcors <- matrix(0, p, p)
  C     <- R

  for (j in seq_len(p - 1L)) {
    idx <- seq.int(j + 1L, p)

    pcors[j, idx] <- C[j, idx]
    pcors[idx, j] <- C[idx, j]

    if (j < p - 1L) {
      r_j   <- C[j, idx]
      denom <- sqrt(pmax(1 - r_j^2, 0))
      d_out <- outer(denom, denom)
      r_out <- outer(r_j,   r_j)
      safe  <- ifelse(d_out > .Machine$double.eps, d_out, 1)
      C[idx, idx] <- (C[idx, idx] - r_out) / safe
    }
  }

  rownames(pcors) <- colnames(pcors) <- nms
  pcors
}
