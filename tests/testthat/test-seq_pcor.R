library(testthat)
library(cpcor)

# Helper: build a valid 2x2 correlation matrix
R2 <- function(r) matrix(c(1, r, r, 1), 2, 2)

test_that("seq_pcor returns a matrix of the same dimension", {
  R <- matrix(c(1, .5, .3, .5, 1, .4, .3, .4, 1), 3, 3)
  pc <- seq_pcor(R)
  expect_true(is.matrix(pc))
  expect_equal(dim(pc), c(3L, 3L))
})

test_that("diagonal of seq_pcor output is zero", {
  R <- matrix(c(1, .5, .3, .5, 1, .4, .3, .4, 1), 3, 3)
  pc <- seq_pcor(R)
  expect_equal(diag(pc), rep(0, 3))
})

test_that("seq_pcor output is symmetric", {
  R <- matrix(c(1, .5, .3, .5, 1, .4, .3, .4, 1), 3, 3)
  pc <- seq_pcor(R)
  expect_equal(pc, t(pc))
})

test_that("seq_pcor for 2x2 matrix equals the regular correlation", {
  r  <- 0.6
  pc <- seq_pcor(R2(r))
  expect_equal(pc[1, 2], r)
  expect_equal(pc[2, 1], r)
})

test_that("seq_pcor for identity matrix gives all zeros", {
  pc <- seq_pcor(diag(4))
  expect_equal(pc[upper.tri(pc)], rep(0, 6))
})

test_that("determinant factorisation holds", {
  set.seed(1)
  # Build a random positive-definite correlation matrix via vine
  p <- 5
  R <- cor(matrix(rnorm(200), ncol = p))
  pc <- seq_pcor(R)
  det_from_pcors <- prod(1 - pc[upper.tri(pc)]^2)
  expect_equal(det_from_pcors, det(R), tolerance = 1e-10)
})

test_that("seq_pcor respects variable ordering", {
  R <- matrix(c(1, .5, .3, .5, 1, .4, .3, .4, 1), 3, 3,
              dimnames = list(c("A","B","C"), c("A","B","C")))
  pc_123 <- seq_pcor(R, order = c(1, 2, 3))
  pc_321 <- seq_pcor(R, order = c(3, 2, 1))
  # Different orderings give different sequential partial correlations
  expect_false(isTRUE(all.equal(pc_123[upper.tri(pc_123)],
                                pc_321[upper.tri(pc_321)])))
  # But determinant factorisation still holds under either ordering
  det_321 <- prod(1 - pc_321[upper.tri(pc_321)]^2)
  expect_equal(det_321, det(R), tolerance = 1e-10)
})

test_that("seq_pcor preserves variable names", {
  R <- matrix(c(1, .5, .5, 1), 2, 2,
              dimnames = list(c("X","Y"), c("X","Y")))
  pc <- seq_pcor(R)
  expect_equal(rownames(pc), c("X", "Y"))
  expect_equal(colnames(pc), c("X", "Y"))
})

test_that("seq_pcor errors on non-symmetric input", {
  M <- matrix(c(1, .5, .3, .4, 1, .4, .3, .4, 1), 3, 3)
  expect_error(seq_pcor(M), "symmetric")
})

test_that("seq_pcor errors on bad order argument", {
  R <- matrix(c(1, .5, .5, 1), 2, 2)
  expect_error(seq_pcor(R, order = c(1, 3)), "permutation")
})
