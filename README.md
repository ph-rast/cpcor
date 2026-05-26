
# cpcor

**Complex Partial-Correlation Diagnostic for Determinant Swelling**

Correlation matrices are frequently averaged in psychometric and network
applications — across studies, groups, persons, time windows, or
posterior draws. Entrywise Euclidean averaging is convenient but can
artificially inflate the determinant of the resulting matrix, making it
appear closer to independence than any of the source matrices actually
were. This is *determinant swelling*.

The core mechanism is **sign cancellation**: two partial correlations of
equal magnitude but opposite sign average to zero, yet neither source
matrix is close to independence. A zero average edge is not the same as
an absent edge.

`cpcor` implements the *complex partial-correlation (CPC) embedding*
(Martin & Rast, in prep.) as a lightweight diagnostic. Each sequential
partial correlation $\rho$ is mapped to the point on the unit semicircle

$$z = \rho + i\sqrt{1 - \rho^2}$$

The **real part** records the signed association. The **imaginary part**
records the local determinant contribution $\sqrt{1 - \rho^2}$. When a
real-valued average is near zero, the imaginary average distinguishes
two cases:

| $\bar{s} \approx 1$ | $\bar{s} \ll 1$ |
|----|----|
| Genuinely weak dependence in all source matrices | Strong dependence in each matrix, but sign varies — cancellation, not absence |

## Installation

``` r
# install.packages("remotes")
remotes::install_github("ph-rast/cpcor")
```

## Core functions

| Function | Purpose |
|----|----|
| `seq_pcor(R)` | Decompose a correlation matrix into sequential partial correlations |
| `cpc_embed(R)` | Complex embedding of a single matrix |
| `cpc(matrices, weights)` | Main diagnostic; accepts a list, 3-D array, or single matrix; optional BMA/posterior weights |
| `summary(d)` | Edge-level table with flagged sign-heterogeneous edges |
| `plot(d)` | Scatter plot of \|Re\| vs Im, one point per edge |

------------------------------------------------------------------------

## Examples

``` r
library(cpcor)
```

### 1 · Sequential partial correlations

`seq_pcor()` decomposes a correlation matrix into sequential (Cholesky)
partial correlations $\rho_{jk|1:(j-1)}$ such that the determinant
factorises exactly as a product of $(1 - \rho^2)$ terms:

``` r
R <- matrix(c(1, .5, .3,
              .5,  1, .4,
              .3, .4,  1), 3, 3,
            dimnames = list(c("A", "B", "C"), c("A", "B", "C")))

pc <- seq_pcor(R)
round(pc, 4)
#>     A      B      C
#> A 0.0 0.5000 0.3000
#> B 0.5 0.0000 0.3026
#> C 0.3 0.3026 0.0000

# Determinant factorises exactly
prod(1 - pc[upper.tri(pc)]^2)
#> [1] 0.62
det(R)
#> [1] 0.62
```

Entry `[j, k]` (j \< k) holds $\rho_{jk|1:(j-1)}$; the lower triangle
mirrors it; the diagonal is zero. A different variable `order` gives a
different factorisation but the same determinant.

### 2 · Single-matrix embedding

`cpc_embed()` maps each sequential partial correlation to the unit
semicircle. The real part is the signed correlation; the imaginary part
is $\sqrt{1 - \rho^2}$:

``` r
cpc_embed(matrix(c(1, .5, .5, 1), 2, 2))
#>                [,1]           [,2]
#> [1,] 0.0+1.0000000i 0.5+0.8660254i
#> [2,] 0.5+0.8660254i 0.0+1.0000000i
```

The modulus of every off-diagonal entry equals 1 — all points lie on the
unit semicircle.

### 3 · Minimal swelling example

Two $2 \times 2$ matrices with correlations $r = -0.5$ and $r = +0.5$.
Their average has $r = 0$ and determinant 1, even though neither source
is close to the identity:

``` r
R1 <- matrix(c(1, -.5, -.5, 1), 2, 2)
R2 <- matrix(c(1,  .5,  .5, 1), 2, 2)

d <- cpc(list(R1, R2))
print(d)
#> Complex Partial-Correlation Diagnostic
#> ----------------------------------------
#> Matrices averaged: 2 
#> Variables        : 2 
#> Weights          : uniform
#> 
#> Mean signed partial correlation (Re):
#>     1   2
#> 1   .   0
#> 2   0   .
#> 
#> Mean local-volume component (Im):
#>       1     2
#> 1     . 0.866
#> 2 0.866     .
#> 
#> D_CPC           : 0.7500
#> det(avg)        : 1.0000
#> Swelling ratio  : 1.333
```

The real component is zero — signed association cancelled. The imaginary
component $\bar{s} = 0.866 = \sqrt{0.75}$ is well below 1, flagging that
the edge was not trivially absent in either source matrix. The swelling
ratio 1.33 quantifies how much the determinant of the average exceeds
what the source determinants would predict.

### 4 · Four-node chain GGM with sign-heterogeneous bridge

A chain network $1 - 2 - 3 - 4$ specified by its sequential partial
correlations: $\rho_{12} = 0.35$, $\rho_{23|1} = \pm 0.45$ (the bridge),
$\rho_{34|12} = 0.35$, all others zero. The raw correlation matrices are
back-transformed from these values, so `seq_pcor` recovers exactly
$\pm 0.45$ for the bridge edge.

``` r
# Construct from sequential partial correlations directly
r12 <- 0.35
r23 <- 0.45 * sqrt(1 - r12^2)   # back-transformed raw correlation
r34 <- 0.35 * sqrt(1 - 0.45^2)  # back-transformed raw correlation

R_pos <- matrix(c(
  1,   r12,  0,   0,
  r12, 1,    r23, 0,
  0,   r23,  1,   r34,
  0,   0,    r34, 1), 4, 4,
  dimnames = list(paste0("V", 1:4), paste0("V", 1:4)))

R_neg <- R_pos
R_neg[2, 3] <- R_neg[3, 2] <- -r23
```

``` r
d4 <- cpc(list(R_pos, R_neg))
summary(d4)
#> CPC Diagnostic Summary
#> ----------------------
#> Matrices averaged : 2
#> D_CPC             : 0.6141
#> det(avg)          : 0.7918
#> Swelling ratio    : 1.289
#> 
#> Potentially sign-heterogeneous edges (|Re| < 0.10 and Im < 0.95):
#>    Edge Re    Im
#>  V2--V3  0 0.893
#> 
#> All edges:
#>    Edge   Re     Im  Flag
#>  V1--V2 0.35 0.9367 FALSE
#>  V1--V3 0.00 1.0000 FALSE
#>  V2--V3 0.00 0.8930  TRUE
#>  V1--V4 0.00 1.0000 FALSE
#>  V2--V4 0.00 1.0000 FALSE
#>  V3--V4 0.35 0.9367 FALSE
```

The summary header reports two scalar quantities:

- **D_CPC** is the CPC determinant diagnostic: the product of squared
  mean imaginary components across all sequential partial-correlation
  coordinates, $D_\text{CPC} = \prod_{j<k} \bar{s}_{jk}^2$. It
  summarises how much local dependence the source matrices contained on
  average, regardless of sign.
- **det(avg)** is the determinant of the Euclidean (entrywise) average
  matrix $\bar{R}_E$. A larger determinant means more generalized
  variance — the averaged matrix is closer to independence than the
  source matrices were.
- **Swelling ratio** det(avg) / D_CPC quantifies how much the
  determinant has been inflated by averaging. A ratio of 1.29 here means
  the averaged matrix looks 29% more independent than the source
  matrices actually were.

The Euclidean average has a zero entry for V2–V3, suggesting no bridge.
The CPC diagnostic flags this edge: Im = 0.893 indicates that the bridge
carried substantial dependence in both source networks — the zero
average reflects cancellation, not absence.

Compare V1–V3 (Re = 0, Im = 1.000): the imaginary component is exactly
1, confirming this edge was genuinely absent in both sources — true
independence, not sign cancellation.

The flagging thresholds (`|Re| < 0.10` and `Im < 0.95`) are conventional
starting points, not formally derived. The Im threshold of 0.95
corresponds to source partial correlations averaging at least
$\sqrt{1 - 0.95^2} \approx
0.31$ in magnitude — a reasonable lower bound for “nontrivial
dependence” in many psychometric applications, but too lenient if small
partial correlations (say, 0.10–0.15) are substantively meaningful. Both
thresholds can be adjusted via
`summary(d, threshold_re = ..., threshold_im = ...)` and
`plot(d, threshold_re = ..., threshold_im = ...)`.

### 5 · Diagnostic plot

``` r
plot(d4, label = TRUE)
#> Warning in plot.cpc(d4, label = TRUE): Install 'ggrepel' for non-overlapping
#> labels; falling back to geom_text.
```

<img src="man/figures/README-chain_plot-1.png" alt="CPC diagnostic scatter plot" width="70%" />

Each point is one edge. The x-axis is the absolute mean signed partial
correlation; the y-axis is the mean local-volume component. Edges in the
lower-left region (red) combine a near-zero average with nontrivial
local volume — the signature of sign-heterogeneous cancellation.

------------------------------------------------------------------------

## Weighted averaging and BMA

By default `cpc()` weights all matrices equally. Pass a `weights` vector
to use BMA model weights, importance weights, or any other non-uniform
scheme. Weights are normalised to sum to one internally, so raw model
probabilities can be passed directly.

``` r
# Suppose R_pos receives 60% of posterior weight, R_neg 30%, and a
# near-independence matrix 10%
R_ind <- diag(4)
dimnames(R_ind) <- list(paste0("V", 1:4), paste0("V", 1:4))

d_bma <- cpc(list(R_pos, R_neg, R_ind), weights = c(0.6, 0.3, 0.1))
print(d_bma)
#> Complex Partial-Correlation Diagnostic
#> ----------------------------------------
#> Matrices averaged: 3 
#> Variables        : 4 
#> Weights          : 0.6  0.3  0.1 
#> 
#> Mean signed partial correlation (Re):
#>       V1    V2    V3    V4
#> V1     . 0.315 0.000 0.000
#> V2 0.315     . 0.135 0.000
#> V3 0.000 0.135     . 0.315
#> V4 0.000 0.000 0.315     .
#> 
#> Mean local-volume component (Im):
#>       V1    V2    V3    V4
#> V1     . 0.943 1.000 1.000
#> V2 0.943     . 0.904 1.000
#> V3 1.000 0.904     . 0.943
#> V4 1.000 1.000 0.943     .
#> 
#> D_CPC           : 0.6460
#> det(avg)        : 0.8135
#> Swelling ratio  : 1.259
```

The print output shows the weight vector so it is clear the result is
not a simple average. With 60% weight on the positive-bridge network,
the real component of V2–V3 is no longer exactly zero — the dominant
model pulls it toward positive territory. But the imaginary component
remains well below 1, confirming that the bridge is sign-heterogeneous
across the model space.

------------------------------------------------------------------------

## Use with posterior draws (MCMC)

`cpc()` accepts a $p \times p \times N$ array directly, so posterior
samples from a Bayesian GGM can be passed without any reshaping. The
example below uses the PTSD symptom data included in the
[BGGM](https://github.com/donaldRwilliams/BGGM) package:

``` r
library(BGGM)

# Fit an exploratory Bayesian GGM (partial correlations) to PTSD symptoms
fit <- BGGM::explore(ptsd, iter = 5000)

# fit$post_samp$pcors is a p x p x iter array of posterior partial correlations
# (diagonal = 0, not 1 — use from_pcors = TRUE to bypass the Cholesky step)
d <- cpc(fit$post_samp$pcors, from_pcors = TRUE)
summary(d)
plot(d, label = TRUE)
```

A near-zero posterior mean edge (Re $\approx$ 0) with Im $\ll$ 1
indicates that the posterior distribution spans zero — the partial
correlation is genuinely sign-uncertain across draws — rather than
concentrating near zero because the association is truly weak.

For model-averaged posteriors where each draw carries an importance
weight (e.g. from SMC or importance sampling), pass those weights
directly:

``` r
d <- cpc(fit$post_samp$pcors, from_pcors = TRUE, weights = importance_weights)
summary(d)
```

------------------------------------------------------------------------

## Reference

Martin, S. R. & Rast, P. (in prep.). *When zero correlation is not
independence: A complex-geometric view of determinant swelling.* Target
journal: *Psychometrika.*
