#' Complex partial-correlation embedding of a single matrix
#'
#' @description
#' Maps a correlation matrix to its complex partial-correlation (CPC)
#' embedding. Each sequential partial correlation \eqn{\rho_{jk}} is
#' represented as the point on the unit semicircle
#' \deqn{z_{jk} = \rho_{jk|1:(j-1)} + i\sqrt{1 - \rho_{jk|1:(j-1)}^2}.}
#' The real part carries the signed association; the imaginary part
#' \eqn{\sqrt{1-\rho^2}} is the local determinant contribution for that
#' coordinate (see [seq_pcor] for the factorisation).
#'
#' @param R A symmetric positive-definite correlation matrix.
#' @param order Integer vector. Variable ordering (see [seq_pcor]).
#'
#' @return A complex matrix of the same dimension as `R`. Upper triangle
#'   contains the embeddings; lower triangle mirrors it; diagonal is `0 + 1i`.
#'
#' @examples
#' R <- matrix(c(1, .5, .5, 1), 2, 2)
#' cpc_embed(R)   # real = 0.5, imaginary = sqrt(1 - 0.5^2) = 0.866
#'
#' @export
cpc_embed <- function(R, order = seq_len(nrow(R))) {
  pc <- seq_pcor(R, order)
  im <- sqrt(pmax(1 - pc^2, 0))
  z  <- matrix(complex(real = as.vector(pc), imaginary = as.vector(im)),
               nrow = nrow(pc), dimnames = dimnames(pc))
  z
}


#' Complex partial-correlation diagnostic for determinant swelling
#'
#' @description
#' Computes the CPC diagnostic for a collection of correlation matrices.
#' For each sequential partial-correlation coordinate the diagnostic records:
#'
#' * **Real component** \eqn{\bar{\rho}_{jk}}: weighted mean signed partial
#'   correlation, \eqn{\sum_n w_n \rho_{n,jk|1:(j-1)}}.
#' * **Imaginary component** \eqn{\bar{s}_{jk}}: weighted mean local-volume
#'   quantity, \eqn{\sum_n w_n \sqrt{1 - \rho_{n,jk}^2}}.
#'
#' Uniform weights (\eqn{w_n = 1/N}) recover the simple arithmetic mean.
#' Non-uniform weights (e.g. BMA model weights or importance weights for
#' posterior draws) allow the diagnostic to reflect the contribution of each
#' matrix proportionally.
#'
#' When the real component of an averaged edge is near zero, the imaginary
#' component distinguishes two cases:
#' * \eqn{\bar{s}_{jk} \approx 1}: the partial correlation was genuinely
#'   small in all source matrices (true near-independence).
#' * \eqn{\bar{s}_{jk} \ll 1}: the partial correlation had nontrivial
#'   magnitude in each source matrix but varied in sign — the zero average
#'   reflects cancellation, not absence of dependence.
#'
#' The companion scalar \eqn{D_\mathrm{CPC}} summarises this across all
#' coordinates:
#' \deqn{D_\mathrm{CPC} = \prod_{k=2}^p \prod_{j=1}^{k-1} \bar{s}_{jk}^2.}
#' Comparing \eqn{D_\mathrm{CPC}} with \eqn{\det(\bar{R}_E)} (the
#' determinant of the Euclidean average) quantifies how much of the
#' swelling is attributable to sign-heterogeneous averaging.
#'
#' @param matrices A list of symmetric positive-definite correlation matrices
#'   (all \eqn{p \times p}, same variable order). A single matrix or a
#'   \eqn{p \times p \times N} array are also accepted.
#' @param order Integer vector. Variable ordering for sequential conditioning.
#'   Defaults to `seq_len(p)`.
#' @param var_names Character vector of variable labels. Inferred from matrix
#'   dimnames when available.
#' @param weights Optional numeric vector of length \eqn{N}. Non-negative
#'   model or posterior weights (e.g. BMA weights). Normalised to sum to one
#'   internally. Defaults to uniform weights (\eqn{1/N} each).
#' @param from_pcors Logical. If `TRUE`, each input matrix is treated as a
#'   GGM partial correlation matrix — as returned, for example, by
#'   `fit$post_samp$pcors` in \pkg{BGGM} — rather than a correlation matrix.
#'   In this mode the off-diagonal entries are embedded directly as
#'   \eqn{z_{ij} = \rho_{ij|\text{rest}} + i\sqrt{1-\rho_{ij|\text{rest}}^2}},
#'   bypassing the sequential (Cholesky) decomposition. The diagnostic
#'   interpretation is the same: \eqn{\bar{s}_{ij} \ll 1} with
#'   \eqn{|\bar{\rho}_{ij}| \approx 0} flags sign-heterogeneous posterior
#'   edges. Because the Cholesky factorisation is not used, the result is
#'   order-independent and `det_avg` is not computed. Defaults to `FALSE`.
#'
#' @return An object of class `"cpc"` with components:
#' \describe{
#'   \item{`p_bar`}{Matrix of mean signed partial correlations (real
#'     component). For `from_pcors = FALSE` these are sequential (Cholesky)
#'     partial correlations; for `from_pcors = TRUE` they are GGM partial
#'     correlations. Upper triangle is meaningful; lower mirrors it; diagonal
#'     is zero.}
#'   \item{`s_bar`}{Matrix of mean local-volume components (imaginary
#'     component). Values lie in \eqn{[0, 1]}; values near 1 indicate
#'     near-zero source partial correlations.}
#'   \item{`D_cpc`}{Scalar CPC determinant diagnostic
#'     (`from_pcors = FALSE` only; `NA` otherwise).}
#'   \item{`det_avg`}{Determinant of the Euclidean average matrix
#'     (`from_pcors = FALSE` only; `NA` otherwise).}
#'   \item{`R_avg`}{Euclidean (entrywise) weighted average of the input matrices.}
#'   \item{`N`}{Number of matrices.}
#'   \item{`p`}{Number of variables.}
#'   \item{`order`}{Variable ordering used (`from_pcors = FALSE` only).}
#'   \item{`var_names`}{Variable labels.}
#'   \item{`weights`}{Normalised weight vector of length \eqn{N}.}
#'   \item{`from_pcors`}{Logical; records which input mode was used.}
#' }
#'
#' @seealso [seq_pcor()], [cpc_embed()], [plot.cpc()], [summary.cpc()]
#'
#' @references
#' Martin, S. R. & Rast, P. (in prep.). When zero correlation is not
#' independence: A complex-geometric view of determinant swelling.
#'
#' Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
#' correlation matrices based on vines and extended onion method.
#' *Journal of Multivariate Analysis*, 100(9), 1989-2001.
#'
#' @examples
#' # Minimal example from the paper: r = -.5 and r = .5
#' R1 <- matrix(c(1, -.5, -.5, 1), 2, 2)
#' R2 <- matrix(c(1,  .5,  .5, 1), 2, 2)
#' d  <- cpc(list(R1, R2))
#' print(d)
#' # D_CPC = 0.75, det(avg) = 1.0, swelling ratio = 1.33
#'
#' # Four-node chain GGM with sign-heterogeneous bridge edge.
#' # Constructed from sequential partial correlations: rho_12 = 0.35,
#' # rho_23|1 = +/-0.45 (bridge), rho_34|12 = 0.35, all others zero.
#' r12 <- 0.35
#' r23 <- 0.45 * sqrt(1 - r12^2)
#' r34 <- 0.35 * sqrt(1 - 0.45^2)
#' R_pos <- matrix(c(
#'   1,   r12,  0,   0,
#'   r12, 1,    r23, 0,
#'   0,   r23,  1,   r34,
#'   0,   0,    r34, 1), 4, 4,
#'   dimnames = list(paste0("V", 1:4), paste0("V", 1:4)))
#' R_neg <- R_pos
#' R_neg[2, 3] <- R_neg[3, 2] <- -r23
#' d <- cpc(list(R_pos, R_neg))
#' summary(d)  # V2--V3 flagged as sign-heterogeneous
#'
#' # BMA example: three matrices with unequal model weights
#' R3 <- diag(4)
#' dimnames(R3) <- list(paste0("V", 1:4), paste0("V", 1:4))
#' d_bma <- cpc(list(R_pos, R_neg, R3), weights = c(0.6, 0.3, 0.1))
#' print(d_bma)
#'
#' # Works with a 3-D array (e.g. MCMC posterior draws)
#' # arr <- array(c(R_pos, R_neg), dim = c(4, 4, 2))
#' # cpc(arr)
#'
#' @export
cpc <- function(matrices, order = NULL, var_names = NULL, weights = NULL,
                from_pcors = FALSE) {
    ## normalise input ──────────────────────────────────────────────────────────
    if (is.matrix(matrices)) {
        matrices <- list(matrices)
    } else if (is.array(matrices) && length(dim(matrices)) == 3L) {
        N_in     <- dim(matrices)[3L]
        matrices <- lapply(seq_len(N_in), function(i) matrices[, , i])
    }
    if (!is.list(matrices) || length(matrices) < 1L)
        stop("'matrices' must be a matrix, a p x p x N array, or a non-empty list.")

    p <- nrow(matrices[[1L]])
    N <- length(matrices)

    if (is.null(order))     order     <- seq_len(p)
    if (is.null(var_names)) var_names <- rownames(matrices[[1L]])
    if (is.null(var_names)) var_names <- as.character(seq_len(p))

    ## validate and normalise weights ───────────────────────────────────────────
    if (is.null(weights)) {
        weights <- rep(1 / N, N)
    } else {
        if (length(weights) != N)
            stop("'weights' must have the same length as the number of matrices (",
                 N, ").")
        if (any(weights < 0))
            stop("'weights' must be non-negative.")
        if (sum(weights) == 0)
            stop("'weights' must not all be zero.")
        weights <- weights / sum(weights)
    }

    ## get partial correlations for each matrix ─────────────────────────────────
    if (from_pcors) {
        pcor_list <- matrices
    } else {
        if (any(abs(diag(matrices[[1L]]) - 1) > 1e-6))
            stop("Matrix 1 does not appear to be a correlation matrix (diagonal != 1).\n",
                 "For GGM partial correlation arrays (e.g. BGGM's fit$post_samp$pcors), ",
                 "set 'from_pcors = TRUE'.")
        pcor_list <- lapply(matrices, seq_pcor, order = order)
    }

    ## real component: weighted mean signed partial correlation ─────────────────
    p_bar <- Reduce("+", Map(function(w, pc) w * pc, weights, pcor_list))

    ## imaginary component: weighted mean local-volume ──────────────────────────
    s_list <- lapply(pcor_list, function(pc) sqrt(pmax(1 - pc^2, 0)))
    s_bar  <- Reduce("+", Map(function(w, s) w * s, weights, s_list))

    ## Local CPC discrepancy
    s_expected <- sqrt(pmax(1 - p_bar^2, 0))
    delta <- pmax(s_expected - s_bar, 0)
    diag(delta) <- 0
    
    ## D_CPC: global determinant diagnostic
    D_cpc <- if (from_pcors) {
                 NA_real_
             } else {
                 prod(s_bar[upper.tri(s_bar)]^2)
             }
    
    ## weighted Euclidean average and its determinant ───────────────────────────
    R_avg   <- Reduce("+", Map(function(w, R) w * R, weights, matrices))
    det_avg <- if (from_pcors) NA_real_ else det(R_avg)

    ## Assign variable names in sequential conditioning order
    if (!from_pcors) {
        var_names <- var_names[order]
    }
    
    rownames(p_bar) <- colnames(p_bar) <- var_names
    rownames(s_bar) <- colnames(s_bar) <- var_names
    rownames(delta) <- colnames(delta) <- var_names

    structure(
        list(p_bar = p_bar, s_bar = s_bar, D_cpc = D_cpc, delta = delta,
             det_avg = det_avg, R_avg = R_avg,
             N = N, p = p, order = order, var_names = var_names,
             weights = weights, from_pcors = from_pcors),
        class = "cpc"
    )
}
