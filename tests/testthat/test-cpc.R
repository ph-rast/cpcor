library(testthat)
library(cpcor)

R2 <- function(r) matrix(c(1, r, r, 1), 2, 2)

# Paper's four-node chain GGM example
R_pos <- matrix(c(
  1.000,  0.399,  0.205,  0.082,
  0.399,  1.000,  0.513,  0.205,
  0.205,  0.513,  1.000,  0.399,
  0.082,  0.205,  0.399,  1.000), 4, 4,
  dimnames = list(paste0("V", 1:4), paste0("V", 1:4)))

R_neg <- matrix(c(
  1.000,  0.399, -0.205, -0.082,
  0.399,  1.000, -0.513, -0.205,
 -0.205, -0.513,  1.000,  0.399,
 -0.082, -0.205,  0.399,  1.000), 4, 4,
  dimnames = list(paste0("V", 1:4), paste0("V", 1:4)))

# ── cpc_embed ────────────────────────────────────────────────────────────────

test_that("cpc_embed returns a complex matrix", {
  z <- cpc_embed(R2(0.5))
  expect_true(is.complex(z))
  expect_equal(dim(z), c(2L, 2L))
})

test_that("cpc_embed real part equals seq_pcor", {
  R <- matrix(c(1, .5, .3, .5, 1, .4, .3, .4, 1), 3, 3)
  z  <- cpc_embed(R)
  pc <- seq_pcor(R)
  expect_equal(Re(z), pc)
})

test_that("cpc_embed imaginary part equals sqrt(1 - rho^2)", {
  R  <- R2(0.5)
  z  <- cpc_embed(R)
  expect_equal(Im(z[1, 2]), sqrt(1 - 0.5^2), tolerance = 1e-10)
})

test_that("Mod of cpc_embed upper triangle equals 1 (unit semicircle)", {
  R  <- matrix(c(1, .5, .3, .5, 1, .4, .3, .4, 1), 3, 3)
  z  <- cpc_embed(R)
  ut <- z[upper.tri(z)]
  expect_equal(Mod(ut), rep(1, length(ut)), tolerance = 1e-10)
})

# ── cpc: basic structure ─────────────────────────────────────────────────────

test_that("cpc returns an object of class 'cpc'", {
  d <- cpc(list(R2(-.5), R2(.5)))
  expect_s3_class(d, "cpc")
})

test_that("cpc accepts a single matrix", {
  d <- cpc(R2(0.3))
  expect_s3_class(d, "cpc")
  expect_equal(d$N, 1L)
})

test_that("cpc accepts a 3-D array", {
  arr <- array(c(R_pos, R_neg), dim = c(4, 4, 2))
  d   <- cpc(arr)
  expect_s3_class(d, "cpc")
  expect_equal(d$N, 2L)
})

test_that("cpc result has expected components", {
  d <- cpc(list(R2(-.5), R2(.5)))
  expect_true(all(c("p_bar", "s_bar", "delta", "D_cpc", "det_avg", "R_avg",
                    "N", "p", "order", "var_names") %in% names(d)))
})

test_that("p_bar, s_bar and delta have correct dimensions", {
  d <- cpc(list(R_pos, R_neg))
  expect_equal(dim(d$p_bar), c(4L, 4L))
  expect_equal(dim(d$s_bar), c(4L, 4L))
  expect_equal(dim(d$delta), c(4L, 4L))
})

test_that("nondefault ordering preserves correct coordinate labels", {
  ord <- c(3L, 1L, 4L, 2L)
  d <- cpc(list(R_pos, R_neg), order = ord)
  nms <- rownames(R_pos)[ord]
  expected <- (seq_pcor(R_pos, order = ord) +
               seq_pcor(R_neg, order = ord)) / 2
  expect_equal(d$var_names, nms)
  expect_equal(d$p_bar, expected, tolerance = 1e-10)
  expect_equal(dimnames(d$s_bar), list(nms, nms))
  expect_equal(dimnames(d$delta), list(nms, nms))
  expect_equal(summary(d)$dat$Edge[1], paste(nms[1:2], collapse = "--"))
})

# ── cpc: paper's minimal example ─────────────────────────────────────────────

test_that("2x2 example: real component cancels to zero", {
  d <- cpc(list(R2(-.5), R2(.5)))
  expect_equal(d$p_bar[1, 2], 0, tolerance = 1e-10)
})

test_that("2x2 example: imaginary component is sqrt(0.75)", {
  d <- cpc(list(R2(-.5), R2(.5)))
  expect_equal(d$s_bar[1, 2], sqrt(0.75), tolerance = 1e-10)
})

test_that("2x2 example: D_cpc equals 0.75", {
  d <- cpc(list(R2(-.5), R2(.5)))
  expect_equal(d$D_cpc, 0.75, tolerance = 1e-10)
})

test_that("2x2 example: det_avg equals 1 (maximal determinant)", {
  d <- cpc(list(R2(-.5), R2(.5)))
  expect_equal(d$det_avg, 1, tolerance = 1e-10)
})

# ── cpc: local CPC discrepancy (Delta) ──────────────────────────────────────

test_that("identical strong associations yield zero local discrepancy", {
  d <- cpc(list(R2(.9), R2(.9)))
  expect_equal(d$delta[1, 2], 0, tolerance = 1e-10)
  expect_equal(d$D_cpc, .19, tolerance = 1e-10)
})

test_that("sign cancellation yields the expected local discrepancy", {
  d <- cpc(list(R2(-.5), R2(.5)))
  expect_equal(d$delta[1, 2], 1 - sqrt(.75), tolerance = 1e-10)
})

test_that("magnitude heterogeneity without sign cancellation yields positive Delta", {
  d <- cpc(list(R2(0), R2(.9)))
  expected <- sqrt(1 - .45^2) - (1 + sqrt(.19)) / 2
  expect_equal(d$delta[1, 2], expected, tolerance = 1e-10)
  expect_gt(d$delta[1, 2], 0)
})

test_that("Delta is symmetric, nonnegative and zero on the diagonal", {
  d <- cpc(list(R_pos, R_neg))
  expect_true(isSymmetric(d$delta, tol = 1e-10))
  expect_true(all(d$delta >= 0))
  expect_true(all(d$delta <= 1))
  expect_equal(unname(diag(d$delta)), rep(0, d$p), tolerance = 1e-10)
})

# ── cpc: single-matrix case (no averaging) ──────────────────────────────────

test_that("single matrix: D_cpc equals det(R)", {
  d <- cpc(R_pos)
  expect_equal(d$D_cpc, det(R_pos), tolerance = 1e-10)
})

test_that("single matrix: det_avg equals det(R)", {
  d <- cpc(R_pos)
  expect_equal(d$det_avg, det(R_pos), tolerance = 1e-10)
})

test_that("single matrix: all local discrepancies are zero", {
  d <- cpc(R2(.5))
  expect_true(all(abs(d$delta) < 1e-10))
  d <- cpc(R_pos)
  expect_true(all(abs(d$delta) < 1e-10))
})

# ── cpc: four-node chain example ────────────────────────────────────────────

test_that("chain example: bridge edge V2--V3 has near-zero real component", {
  d <- cpc(list(R_pos, R_neg))
  expect_equal(d$p_bar["V2", "V3"], 0, tolerance = 1e-10)
})

test_that("chain example: bridge edge V2--V3 has imaginary < 1", {
  d <- cpc(list(R_pos, R_neg))
  expect_true(d$s_bar["V2", "V3"] < 0.95)
})

test_that("chain example: non-bridge edges retain their real component", {
  d <- cpc(list(R_pos, R_neg))
  # V1--V2 edge does not change sign; sequential pcor should be non-zero
  expect_true(abs(d$p_bar["V1", "V2"]) > 0.1)
})

test_that("chain example: swelling ratio > 1", {
  d <- cpc(list(R_pos, R_neg))
  expect_true(d$det_avg / d$D_cpc > 1)
})

# ── summary.cpc ──────────────────────────────────────────────────────────────

test_that("summary.cpc returns a summary.cpc object", {
  d <- cpc(list(R_pos, R_neg))
  s <- summary(d)
  expect_s3_class(s, "summary.cpc")
})

test_that("summary.cpc dat has correct number of rows (p*(p-1)/2)", {
  d <- cpc(list(R_pos, R_neg))
  s <- summary(d)
  expect_equal(nrow(s$dat), 4 * 3 / 2)
})

test_that("summary.cpc reports Delta and both diagnostic flags", {
  d <- cpc(list(R_pos, R_neg))
  s <- summary(d)
  expect_true(all(c("Edge", "Re", "Im", "Delta", "Flag", "NearZero") %in%
                  names(s$dat)))
  expect_equal(s$dat$Delta, d$delta[upper.tri(d$delta)], tolerance = 1e-10)
  expect_identical(s$dat$Flag, s$dat$Delta > s$threshold_delta)
  expect_identical(s$dat$NearZero,
                   abs(s$dat$Re) < s$threshold_re & s$dat$Im < s$threshold_im)
})

test_that("summary.cpc flags V2--V3 for discrepancy and concealed near-zero association", {
  d <- cpc(list(R_pos, R_neg))
  s <- summary(d)
  bridge <- s$dat[s$dat$Edge == "V2--V3", , drop = FALSE]
  expect_equal(nrow(bridge), 1L)
  expect_true(bridge$Flag)
  expect_true(bridge$NearZero)
})

test_that("summary.cpc flags magnitude heterogeneity without a near-zero flag", {
  d <- cpc(list(R2(0), R2(.9)))
  s <- summary(d)
  expect_true(s$dat$Flag)
  expect_false(s$dat$NearZero)
})

test_that("summary.cpc does not flag identical strong associations", {
  d <- cpc(list(R2(.9), R2(.9)))
  s <- summary(d)
  expect_false(s$dat$Flag)
  expect_false(s$dat$NearZero)
})

test_that("summary.cpc respects threshold_delta independently of other thresholds", {
  d <- cpc(list(R2(0), R2(.9)))
  s_low  <- summary(d, threshold_delta = .05)
  s_high <- summary(d, threshold_delta = .20)
  expect_true(s_low$dat$Flag)
  expect_false(s_high$dat$Flag)
  expect_equal(s_high$threshold_delta, .20)
  expect_equal(s_low$dat$Delta, s_high$dat$Delta, tolerance = 1e-10)

  # The flagging criterion is strictly greater than the threshold.
  s_equal <- summary(d, threshold_delta = d$delta[1, 2])
  expect_false(s_equal$dat$Flag)
})

test_that("summary.cpc real and imaginary thresholds affect only NearZero", {
  d <- cpc(list(R2(-.5), R2(.5)))
  s_default <- summary(d)
  s_re <- summary(d, threshold_re = 0, threshold_im = .95)
  s_im <- summary(d, threshold_re = .10, threshold_im = .80)

  expect_true(s_default$dat$NearZero)
  expect_false(s_re$dat$NearZero)
  expect_false(s_im$dat$NearZero)
  expect_identical(s_default$dat$Flag, s_re$dat$Flag)
  expect_identical(s_default$dat$Flag, s_im$dat$Flag)
  expect_equal(s_re$threshold_re, 0)
  expect_equal(s_im$threshold_im, .80)

  # Raising the Delta threshold does not change the NearZero flag.
  s_delta <- summary(d, threshold_delta = .20)
  expect_false(s_delta$dat$Flag)
  expect_true(s_delta$dat$NearZero)
})

# ── weights ──────────────────────────────────────────────────────────────────

test_that("uniform explicit weights give same result as no weights", {
  d_none <- cpc(list(R_pos, R_neg))
  d_unif <- cpc(list(R_pos, R_neg), weights = c(0.5, 0.5))
  expect_equal(d_none$p_bar,   d_unif$p_bar,   tolerance = 1e-10)
  expect_equal(d_none$s_bar,   d_unif$s_bar,   tolerance = 1e-10)
  expect_equal(d_none$delta,   d_unif$delta,   tolerance = 1e-10)
  expect_equal(d_none$D_cpc,   d_unif$D_cpc,   tolerance = 1e-10)
  expect_equal(d_none$det_avg, d_unif$det_avg, tolerance = 1e-10)
})

test_that("weight of 1 on a single matrix collapses to that matrix's result", {
  d_w  <- cpc(list(R_pos, R_neg), weights = c(1, 0))
  d_s  <- cpc(R_pos)
  expect_equal(d_w$p_bar,   d_s$p_bar,   tolerance = 1e-10)
  expect_equal(d_w$s_bar,   d_s$s_bar,   tolerance = 1e-10)
  expect_equal(d_w$delta,   d_s$delta,   tolerance = 1e-10)
  expect_true(all(abs(d_w$delta) < 1e-10))
  expect_equal(d_w$det_avg, d_s$det_avg, tolerance = 1e-10)
})

test_that("unnormalised weights are rescaled to sum to one", {
  d_raw  <- cpc(list(R_pos, R_neg), weights = c(2, 1))
  d_norm <- cpc(list(R_pos, R_neg), weights = c(2/3, 1/3))
  expect_equal(d_raw$p_bar, d_norm$p_bar, tolerance = 1e-10)
  expect_equal(d_raw$delta, d_norm$delta, tolerance = 1e-10)
})

test_that("stored weights sum to one", {
  d <- cpc(list(R_pos, R_neg), weights = c(3, 1))
  expect_equal(sum(d$weights), 1, tolerance = 1e-10)
})

test_that("weighted p_bar matches manual weighted sum", {
  w <- c(0.6, 0.4)
  d <- cpc(list(R_pos, R_neg), weights = w)
  pc_pos <- seq_pcor(R_pos)
  pc_neg <- seq_pcor(R_neg)
  expected_p_bar <- w[1] * pc_pos + w[2] * pc_neg
  expect_equal(d$p_bar, expected_p_bar, tolerance = 1e-10)
})

test_that("weighted Delta matches manual calculation", {
  w <- c(.75, .25)
  r <- c(0, .9)
  d <- cpc(list(R2(r[1]), R2(r[2])), weights = w)
  expected_re <- sum(w * r)
  expected_im <- sum(w * sqrt(1 - r^2))
  expected_delta <- sqrt(1 - expected_re^2) - expected_im
  expect_equal(d$delta[1, 2], expected_delta, tolerance = 1e-10)
})

test_that("weights error on wrong length", {
  expect_error(cpc(list(R_pos, R_neg), weights = c(0.5, 0.3, 0.2)), "length")
})

test_that("weights error on negative value", {
  expect_error(cpc(list(R_pos, R_neg), weights = c(1.5, -0.5)), "non-negative")
})

test_that("weights error when all zero", {
  expect_error(cpc(list(R_pos, R_neg), weights = c(0, 0)), "zero")
})

# ── print methods ────────────────────────────────────────────────────────────

test_that("print.cpc produces output without error", {
  d <- cpc(list(R_pos, R_neg))
  expect_output(print(d))
})

test_that("print.summary.cpc produces output without error", {
  d <- cpc(list(R_pos, R_neg))
  expect_output(print(summary(d)))
})

# ── plot.cpc ─────────────────────────────────────────────────────────────────

test_that("plot.cpc returns a ggplot object", {
  d   <- cpc(list(R_pos, R_neg))
  plt <- plot(d)
  expect_true(inherits(plt, "ggplot"))
})

# ── from_pcors ───────────────────────────────────────────────────────────────

# Helper: fully conditioned GGM partial correlations from the precision matrix.
# The diagonal is zero, as in the GGM partial-correlation input format.
as_pcor_mat <- function(R) {
  pc <- -cov2cor(solve(R))
  diag(pc) <- 0
  pc
}

test_that("from_pcors = TRUE returns a cpc object", {
  pc1 <- as_pcor_mat(R_pos)
  pc2 <- as_pcor_mat(R_neg)
  d   <- cpc(list(pc1, pc2), from_pcors = TRUE)
  expect_s3_class(d, "cpc")
})

test_that("from_pcors = TRUE sets det_avg and D_cpc to NA", {
  pc1 <- as_pcor_mat(R_pos)
  d   <- cpc(list(pc1), from_pcors = TRUE)
  expect_true(is.na(d$det_avg))
  expect_true(is.na(d$D_cpc))
})

test_that("from_pcors = TRUE stores from_pcors = TRUE in output", {
  pc1 <- as_pcor_mat(R_pos)
  d   <- cpc(list(pc1), from_pcors = TRUE)
  expect_true(d$from_pcors)
})

test_that("from_pcors = TRUE: p_bar and s_bar match direct embedding of single matrix", {
  pc1 <- as_pcor_mat(R_pos)
  d   <- cpc(list(pc1), from_pcors = TRUE)
  ut  <- upper.tri(pc1)
  expect_equal(d$p_bar[ut], pc1[ut], tolerance = 1e-10)
  expect_equal(d$s_bar[ut], sqrt(1 - pc1[ut]^2), tolerance = 1e-10)
  expect_true(all(abs(d$delta) < 1e-10))
})

test_that("from_pcors = TRUE: Delta matches direct embedding of multiple matrices", {
  pc1 <- as_pcor_mat(R_pos)
  pc2 <- as_pcor_mat(R_neg)
  d <- cpc(list(pc1, pc2), from_pcors = TRUE)
  expected_re <- (pc1 + pc2) / 2
  expected_im <- (sqrt(1 - pc1^2) + sqrt(1 - pc2^2)) / 2
  ut <- upper.tri(pc1)
  expect_equal(d$delta[ut],
               (sqrt(1 - expected_re^2) - expected_im)[ut],
               tolerance = 1e-10)
  expect_gt(d$delta["V2", "V3"], .05)
})

test_that("from_pcors = TRUE: 2x2 agrees locally with standard mode", {
  # For a 2x2 correlation matrix, the single sequential partial correlation
  # equals the zero-order correlation itself.
  r <- c(0, .9)
  R <- lapply(r, R2)
  pc <- lapply(r, function(x) matrix(c(0, x, x, 0), 2, 2))
  d_std  <- cpc(R)
  d_pcor <- cpc(pc, from_pcors = TRUE)
  expect_equal(d_std$p_bar, d_pcor$p_bar, tolerance = 1e-10)
  expect_equal(d_std$s_bar, d_pcor$s_bar, tolerance = 1e-10)
  expect_equal(d_std$delta, d_pcor$delta, tolerance = 1e-10)
})

test_that("from_pcors = FALSE errors when diagonal != 1", {
  pc1 <- as_pcor_mat(R_pos)   # diagonal = 0
  expect_error(cpc(list(pc1), from_pcors = FALSE), "correlation matrix")
})

test_that("print.cpc works without error when from_pcors = TRUE", {
  pc1 <- as_pcor_mat(R_pos)
  d   <- cpc(list(pc1, as_pcor_mat(R_neg)), from_pcors = TRUE)
  expect_output(print(d))
})

test_that("summary.cpc works without error when from_pcors = TRUE", {
  pc1 <- as_pcor_mat(R_pos)
  d   <- cpc(list(pc1, as_pcor_mat(R_neg)), from_pcors = TRUE)
  expect_output(print(summary(d)))
})
