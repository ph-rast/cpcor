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
#' indicates nontrivial local dependence — the signature of sign-heterogeneous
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
#' @param ... Currently ignored.
#'
#' @return An object of class `"summary.cpc"`.
#' @export
summary.cpc <- function(object,
                        threshold_re = 0.1,
                        threshold_im = 0.95,
                        threshold_delta =  0.05, ...) {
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
         p            = x$p),
    class = "summary.cpc"
  )
}


#' @export
print.summary.cpc <- function(x, ...) {
  cat("CPC Diagnostic Summary\n")
  cat("----------------------\n")
  cat(sprintf("Matrices averaged : %d\n", x$N))
  cat(sprintf("D_CPC             : %.4f\n", x$D_cpc))
  if (!is.na(x$det_avg)) {
    cat(sprintf("det(avg)          : %.4f\n", x$det_avg))
    if (x$D_cpc > .Machine$double.eps)
      cat(sprintf("Swelling ratio    : %.3f\n", x$det_avg / x$D_cpc))
  }
  cat("\n")

  flagged <- x$dat[x$dat$Flag, , drop = FALSE]
  
##  if (nrow(flagged) > 0L) {
##     cat(sprintf(
##       "Sign-cancellation edges (|Re| < %.2f and Im < %.2f):\n",
##       x$threshold_re, x$threshold_im
##     ))
##     print(flagged[, c("Edge", "Re", "Im")], row.names = FALSE)
##     cat("\n")
##   } else {
##     ratio <- if (!is.na(x$det_avg) && x$D_cpc > .Machine$double.eps)
##       x$det_avg / x$D_cpc else NA_real_
##     if (!is.na(ratio) && ratio > 1.05) {
##       cat(sprintf(
##           "No sign-cancellation edges detected. Swelling (ratio %.3f) reflects\n
## magnitude heterogeneity across source matrices.\n\n",
##         ratio
##       ))
##     } else {
##       cat("No sign-cancellation edges detected.\n\n")
##     }
##   }

  if (nrow(flagged) > 0L) {
      cat(sprintf(
          "Local CPC discrepancies exceeding %.3f:\n",
          x$threshold_delta
      ))
      print(flagged, digits = 4L, row.names = FALSE)
  } else {
      cat("No local CPC discrepancies exceed the threshold.\n")
  }
  
  cat("\nAll edges:\n")
  print(x$dat, row.names = FALSE)
  invisible(x)
}


#' Plot a CPC diagnostic object
#'
#' @description
#' Scatter plot of absolute mean signed partial correlation \eqn{|\bar{\rho}|}
#' (x-axis) against mean local-volume component \eqn{\bar{s}} (y-axis), one
#' point per edge. The dashed lines divide the plot into four regions:
#'
#' * **Upper right**: large signed association, large local volume — strong,
#'   consistent edges.
#' * **Upper left**: near-zero average, local volume near 1 — genuinely weak
#'   edges.
#' * **Lower left** (flagged in red): near-zero average but local volume well
#'   below 1 — sign-heterogeneous edges whose dependence has been cancelled
#'   by averaging.
#' * **Lower right**: large signed association but lower local volume — strong
#'   edges with some sign variation.
#'
#' @param x An object of class `"cpc"`.
#' @param threshold_re Numeric. Vertical dashed line position (default 0.1).
#' @param threshold_im Numeric. Horizontal dashed line position (default 0.95).
#' @param label Logical. Label points with edge names. If the `ggrepel`
#'   package is installed, labels are non-overlapping (default `FALSE`).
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
            labels = c("FALSE" = "no sign cancellation", "TRUE" = "sign cancellation(Re≈0, Im<1)"),
                     name   = NULL
                 ) +
   #     ggplot2::geom_vline(xintercept = threshold_re, linetype = "dashed",
   #                         color = "grey50") +
   #     ggplot2::geom_hline(yintercept = threshold_im, linetype = "dashed",
                                        #                         color = "grey50") +
       ggplot2::geom_line(
                    data = curve,
                    ggplot2::aes(x = abs_re, y = im),
                    inherit.aes = FALSE
                ) +
       ggplot2::geom_line(
                    data = cutoff_curve,
                    ggplot2::aes(x = abs_re, y = cutoff),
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
