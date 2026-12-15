#' @importFrom rlang .data
#' @importFrom ggplot2 ggplot aes geom_point scale_color_manual geom_vline
#' @importFrom ggplot2 geom_hline geom_text labs ylim theme_minimal theme
#' @importFrom ggplot2 element_text annotate
NULL


#' @export
print.cpc <- function(x, digits = 3L, ...) {
  cat("Complex Partial-Correlation Diagnostic\n")
  cat("----------------------------------------\n")
  cat("Matrices averaged:", x$N, "\n")
  cat("Variables        :", x$p, "\n")
  uniform <- isTRUE(all.equal(x$weights, rep(1 / x$N, x$N)))
  if (uniform) {
    cat("Weights          : uniform\n")
  } else {
    cat("Weights          :", paste(round(x$weights, 3), collapse = "  "), "\n")
  }
  cat("\n")

  p_pr <- round(x$p_bar, digits)
  s_pr <- round(x$s_bar, digits)
  diag(p_pr) <- diag(s_pr) <- NA_real_

  delta_pr <- round(x$delta, digits)
  diag(delta_pr) <- NA_real_

  cat("Mean signed partial correlation (Re):\n")
  print(p_pr, na.print = "  .")
  cat("\n")

  cat("Mean local-volume component (Im):\n")
  print(s_pr, na.print = "  .")
  cat("\n")

  cat("Local CPC discrepancy (Delta):\n")
  print(delta_pr, na.print = "  .")
  cat("\n")

  if (!is.na(x$D_cpc)) {
      cat(sprintf("D_CPC           : %.4f\n", x$D_cpc))
  }
  if (!is.na(x$det_avg)) {
    cat(sprintf("det(avg)        : %.4f\n", x$det_avg))
    swelling <- if (x$D_cpc > .Machine$double.eps) x$det_avg / x$D_cpc else NA_real_
    if (!is.na(swelling))
      cat(sprintf("Swelling ratio  : %.3f\n", swelling))
  }
  invisible(x)
}


#' Summarise a CPC diagnostic object
#'
#' @description
#' Produces an edge-level table of real and imaginary components, and flags
#' edges where the real component is near zero but the imaginary component
#' indicates nontrivial local dependence, the signature of sign-heterogeneous
#' cancellation.
#'
#' @param object An object of class `"cpc"`.
#' @param threshold_re Numeric. Edges with \eqn{|\bar{\rho}|} below this
#'   value are considered near zero (default 0.1, a conventional small-effect
#'   threshold for partial correlations).
#' @param threshold_im Numeric. Edges with \eqn{\bar{s}} below this value are
#'   considered to carry nontrivial local volume (default 0.95, which
#'   corresponds to source partial correlations averaging at least
#'   \eqn{\sqrt{1 - 0.95^2} \approx 0.31} in magnitude). Both defaults are
#'   conventional starting points; appropriate values depend on the scale of
#'   partial correlations in the application.
#' @param threshold_delta Numeric. Edges with a local CPC discrepancy
#'   \eqn{\Delta_{jk}} exceeding this value are flagged (default 0.05),
#'   regardless of whether the source partial correlations differ in
#'   magnitude, direction, or both. The default serves as a descriptive
#'   benchmark rather than a formal statistical decision criterion and
#'   can be adjusted according to the substantive context.
#' @param print_all_edges Logical. If `FALSE` (default), the full
#'   edge table is printed only for matrices with at most 10 variables.
#'   Edges satisfying either the local CPC discrepancy criterion
#'   or the near-zero association criterion are always printed.
#'   Set to `TRUE` to print all edges regardless of matrix dimension.
#' @param ... Currently ignored.
#'
#' @return An object of class `"summary.cpc"`.
#' @export
summary.cpc <- function(object,
                        threshold_re = 0.1,
                        threshold_im = 0.95,
                        threshold_delta =  0.05,
                        print_all_edges = FALSE, ...) {
  x   <- object
  p   <- x$p
  nms <- x$var_names

  n_edges <- p * (p - 1L) / 2L
  rows    <- vector("list", n_edges)
  idx     <- 1L

  for (k in 2:p) {
    for (j in seq_len(k - 1L)) {
      re <- x$p_bar[j, k]
      im <- x$s_bar[j, k]
      delta <- x$delta[j, k]
      
      rows[[idx]] <- data.frame(
          Edge = paste0(nms[j], "--", nms[k]),
          Re = re,
          Im = im,
          Delta = delta,
          Flag = delta > threshold_delta,
          NearZero = abs(re) < threshold_re &
              im < threshold_im,
          stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }
  dat <- do.call(rbind, rows)
  row.names(dat) <- NULL

  structure(
    list(dat          = dat,
         D_cpc        = x$D_cpc,
         det_avg      = x$det_avg,
         threshold_re = threshold_re,
         threshold_im = threshold_im,
         threshold_delta = threshold_delta,
         N            = x$N,
         p            = x$p,
         print_all_edges = print_all_edges),
    class = "summary.cpc"
  )
}


#' @export
print.summary.cpc <- function(x, ...) {
    
    ## Determine whether to print all edges
    print_edges <- x$p <= 10L || x$print_all_edges
    
    cat("CPC Diagnostic Summary\n")
    cat("----------------------\n")
    cat(sprintf("Matrices averaged : %d\n", x$N))

    if (!is.na(x$D_cpc)) {
        cat(sprintf("D_CPC             : %.4f\n", x$D_cpc))
    }

    if (!is.na(x$det_avg)) {
        cat(sprintf("det(avg)          : %.4f\n", x$det_avg))
        if (!is.na(x$D_cpc) && x$D_cpc > .Machine$double.eps)
            cat(sprintf("Swelling ratio    : %.3f\n",
                        x$det_avg / x$D_cpc))
    }
    cat("\n")

    ## Always print edges satisfying either diagnostic criterion
    flagged <- x$dat[x$dat$Flag | x$dat$NearZero, , drop = FALSE]

    if (nrow(flagged) > 0L) {
        cat(sprintf(
            "Flagged edges (%d of %d):\n",
            nrow(flagged), nrow(x$dat)
        ))
        cat(sprintf("  Flag     : Delta > %.3f\n",
                    x$threshold_delta))
        cat(sprintf("  NearZero : |Re| < %.3f and Im < %.3f\n",
                    x$threshold_re, x$threshold_im))

        print(flagged, digits = 4L, row.names = FALSE)
    } else {
        cat("No edges satisfy either flagging criterion.\n")
    }

    ## Print all edges for small matrices or upon request
    if (print_edges) {
        cat("\nAll edges:\n")
        print(x$dat, digits = 4L, row.names = FALSE)
    } else {
        cat("\nFull edge table suppressed.",
            "\nUse summary(..., print_all_edges = TRUE)",
            "to display all edges.\n")
    }

    invisible(x)
}

#' Plot a CPC diagnostic object
#'
#' @description
#' Scatter plot of the absolute mean signed partial correlation
#' \eqn{|\bar{\rho}_{jk}|} (x-axis) against the mean local-volume
#' component \eqn{\bar{s}_{jk}} (y-axis), with one point per
#' partial-correlation coordinate.
#'
#' The solid curve represents the unit-circle reference,
#' \eqn{\sqrt{1-\bar{\rho}_{jk}^2}}. The vertical distance
#' between a point and this curve corresponds to the local
#' CPC discrepancy
#' \eqn{\Delta_{jk} = \sqrt{1-\bar{\rho}_{jk}^2}-\bar{s}_{jk}}.
#'
#' The dashed curve represents the user-defined discrepancy
#' threshold.
#'
#' * **Blue points**: local CPC discrepancies at or below
#'   the threshold.
#' * **Red points**: local CPC discrepancies exceeding
#'   the threshold.
#'
#' Points on the solid reference curve indicate identical
#' partial correlations across all positively weighted source
#' matrices, up to numerical precision. Departures from the
#' reference curve indicate heterogeneity in the source
#' partial correlations, regardless of whether they differ
#' in magnitude, direction, or both.
#'
#' Red points do not necessarily indicate sign cancellation.
#' Of particular interest are points near the left boundary
#' of the plot that fall substantially below the reference
#' curve, where a near-zero average association may conceal
#' nontrivial dependence in the source matrices.
#'
#' @param x An object of class `"cpc"`.
#' @param threshold_re Numeric. Threshold for the absolute mean real
#'   component (default 0.10). Currently unused by the plot method.
#' @param threshold_im Numeric. Threshold for the mean imaginary
#'   component (default 0.95). Currently unused by the plot method.
#' @param threshold_delta Numeric. Threshold for the local CPC discrepancy
#'   \eqn{\Delta_{jk}} (default 0.05). Coordinates exceeding this threshold
#'   are highlighted. The dashed curve represents the threshold as a
#'   vertical displacement from the unit semicircle.
#' @param label Logical. Whether to label points with their corresponding
#'   edge names (default `FALSE`). If the `ggrepel` package is installed,
#'   label overlap is minimized automatically.
#' @param ... Currently ignored.
#'
#' @return A `ggplot` object.
#' @export
plot.cpc <- function(x,
                     threshold_re = 0.10,
                     threshold_im = 0.95,
                     threshold_delta = 0.05,
                     label = FALSE, ...) {
    
  p   <- x$p
  nms <- x$var_names

    n_edges <- p * (p - 1L) / 2L
    edge    <- character(n_edges)
    abs_re  <- numeric(n_edges)
    im      <- numeric(n_edges)
    delta   <- numeric(n_edges)
    idx     <- 1L

  for (k in 2:p) {
    for (j in seq_len(k - 1L)) {
      edge[idx]   <- paste0(nms[j], "--", nms[k])
      abs_re[idx] <- abs(x$p_bar[j, k])
      im[idx]     <- x$s_bar[j, k]
      delta[idx]  <- x$delta[j, k]
      idx <- idx + 1L
    }
  }

  ## Add curve representing half unit-circle and vertical distance from
  ## unit circle to im contribution
  curve <- data.frame(
      abs_re = seq(0, 1, length.out = 1001)
  )

  curve$im <- sqrt(1 - curve$abs_re^2)
  
  curve$cutoff <- curve$im - threshold_delta
  
  cutoff_curve <- curve[curve$cutoff >= 0, ]



  
    ##  flag <- abs_re < threshold_re & im < threshold_im
    flag <- delta > threshold_delta
    
  dat  <- data.frame(edge = edge, abs_re = abs_re, im = im, flag = flag,
                     stringsAsFactors = FALSE)
  
  swelling_str <- if (!is.na(x$det_avg) && x$D_cpc > .Machine$double.eps)
    sprintf("%.3f", x$det_avg / x$D_cpc) else "NA"

    p_out <- ggplot2::ggplot(
                          dat, ggplot2::aes(x = .data$abs_re, y = .data$im, color = .data$flag)
                      ) +
        ggplot2::geom_point(size = 2.5) +
        ggplot2::scale_color_manual(
            values = c("FALSE" = "steelblue", "TRUE" = "firebrick"),
            labels = c(
                "FALSE" = "At or below discrepancy threshold",
                "TRUE" = "Above discrepancy threshold"),
            name   = NULL
            ) +
   #     ggplot2::geom_vline(xintercept = threshold_re, linetype = "dashed",
   #                         color = "grey50") +
   #     ggplot2::geom_hline(yintercept = threshold_im, linetype = "dashed",
                                        #                         color = "grey50") +
       ggplot2::geom_line(
                    data = curve,
                    ggplot2::aes(x = .data$abs_re, y = .data$im),
                    inherit.aes = FALSE
                ) +
       ggplot2::geom_line(
                    data = cutoff_curve,
                    ggplot2::aes(x = .data$abs_re, y = .data$cutoff),
                    inherit.aes = FALSE,
                    linetype = "dashed",
                    colour = "grey50"
                )+
       ggplot2::labs(
                   x = expression("|" * bar(rho) * "| (absolute mean signed partial correlation)"),
                   y = expression(bar(s) * " (mean local-volume component)"),
                   title    = "Complex Partial-Correlation Diagnostic",
                   subtitle = sprintf(
                       "N = %d matrices,  p = %d variables,  swelling ratio = %s",
                       x$N, x$p, swelling_str)
               ) +
        ggplot2::ylim(0, 1) +
        ggplot2::theme_minimal() +
        ggplot2::theme(legend.position = "bottom")

  if (label) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p_out <- p_out +
        ggrepel::geom_text_repel(
          ggplot2::aes(label = .data$edge), size = 2.5, show.legend = FALSE
        )
    } else {
      warning("Install 'ggrepel' for non-overlapping labels; falling back to geom_text.")
      p_out <- p_out +
        ggplot2::geom_text(ggplot2::aes(label = .data$edge), size = 2.5,
                           vjust = -0.6, show.legend = FALSE)
    }
  }

  p_out
}
