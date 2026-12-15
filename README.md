
# cpcor

**Complex Partial-Correlation Diagnostic for Determinant Swelling**

Correlation matrices are frequently averaged in psychometric and network
applications — across studies, groups, persons, time windows, or
posterior draws. Entrywise Euclidean averaging is convenient but can
inflate the determinant of the resulting matrix relative to those of the
source matrices. This phenomenon is known as *determinant swelling*.

For two-variable correlation matrices, the difference between the
determinant of the average and the average of the source determinants is
exactly the empirical variance of the correlations (using divisor $N$).
Heterogeneity in magnitude, direction, or both can therefore produce
swelling. **Sign cancellation** is a particularly striking example:
correlations of opposite sign may average to zero even though the source
associations are nonzero. For higher-dimensional matrices, determinant
comparisons depend on the reference quantity used.

`cpcor` implements the *complex partial-correlation (CPC) embedding*
(Martin & Rast, in prep.) as a lightweight diagnostic. Under a common
variable ordering, each sequential partial correlation $\rho$ is mapped
to a point on the upper unit semicircle:

$$z = \rho + i\sqrt{1 - \rho^2}$$

Averaging these complex coordinates across matrices gives two
components:

- **Real component** $\bar{\rho}$: the mean signed association.
- **Imaginary component** $\bar{s} = \overline{\sqrt{1-\rho^2}}$: the
  mean local-volume component (the mean square root of the local
  determinant factor).

The **local CPC discrepancy** measures the vertical distance between the
averaged complex coordinate and the unit semicircle:

$$\Delta_{jk} = \sqrt{1-\bar{\rho}_{jk}^{\,2}} - \bar{s}_{jk}.$$

By Jensen’s inequality, $\Delta_{jk}\geq 0$ and it is zero if and only
if all source partial correlations in that coordinate are identical
(among sources with positive weights). It captures discrepancies due to
heterogeneity in magnitude, direction, or both. An imaginary component
below one alone does not imply heterogeneity: identical nonzero
correlations also have this property.

| Source correlations | Mean real | Mean imaginary | Local discrepancy | Flag | NearZero |
|---------------------|----------:|---------------:|------------------:|------|----------|
| 0, 0                |     0.000 |          1.000 |             0.000 | No   | No       |
| 0.90, 0.90          |     0.900 |          0.436 |             0.000 | No   | No       |
| -0.50, 0.50         |     0.000 |          0.866 |             0.134 | Yes  | Yes      |
| 0, 0.90             |     0.450 |          0.718 |             0.175 | Yes  | No       |

The primary `Flag` criterion is $\Delta_{jk} > 0.05$ by default. The
supplementary `NearZero` criterion identifies near-zero average signed
associations ($|\bar{\rho}_{jk}| < 0.10$) with nontrivial source
dependence ($\bar{s}_{jk} < 0.95$). Both are descriptive,
user-adjustable criteria, not statistical tests. A `NearZero` flag does
not establish sign reversal.

For ordinary correlation-matrix inputs, the **global CPC determinant
diagnostic** is $D_{\mathrm{CPC}}=\prod_{j<k}\bar{s}_{jk}^2$. The
determinant of the entrywise average divided by this quantity is
reported as the swelling ratio, $\det(\bar{R}_E)/D_{\mathrm{CPC}}$. This
ratio compares the two volume summaries; it is not guaranteed to be at
least one for $p>2$. The local discrepancies and $D_{\mathrm{CPC}}$
depend on the chosen variable ordering. The ordering must be held fixed
across the source matrices. The package is a diagnostic tool, not a new
matrix mean.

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
| `cpc(matrices, weights = ...)` | Main diagnostic; returns mean components, local discrepancies, and global determinant summaries for correlation-matrix inputs |
| `summary(d)` | Coordinate-level table with `Re`, `Im`, `Delta`, `Flag`, and `NearZero` |
| `plot(d)` | Scatter plot of \|Re\| vs Im with semicircle and discrepancy threshold |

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
#> Local CPC discrepancy (Delta):
#>       1     2
#> 1     . 0.134
#> 2 0.134     .
#> 
#> D_CPC           : 0.7500
#> det(avg)        : 1.0000
#> Swelling ratio  : 1.333
```

The real component is zero — the signed association cancels. The
imaginary component is $\bar{s}=\sqrt{0.75}\approx0.866$, yielding
$\Delta=1-\sqrt{0.75}\approx0.134$. Both `Flag` and `NearZero` are true
at the default thresholds. The ratio $1/0.75\approx1.33$ indicates that
the averaged determinant is about 33% larger than $D_{\mathrm{CPC}}$,
which in this example equals the determinant of each source matrix.

``` r
summary(d)
#> CPC Diagnostic Summary
#> ----------------------
#> Matrices averaged : 2
#> D_CPC             : 0.7500
#> det(avg)          : 1.0000
#> Swelling ratio    : 1.333
#> 
#> Flagged edges (1 of 1):
#>   Flag     : Delta > 0.050
#>   NearZero : |Re| < 0.100 and Im < 0.950
#>  Edge Re    Im Delta Flag NearZero
#>  1--2  0 0.866 0.134 TRUE     TRUE
#> 
#> All edges:
#>  Edge Re    Im Delta Flag NearZero
#>  1--2  0 0.866 0.134 TRUE     TRUE
```

Magnitude heterogeneity without sign cancellation is also detected:

``` r
R0 <- diag(2)
R9 <- matrix(c(1, .9, .9, 1), 2, 2)
d_mag <- cpc(list(R0, R9))
summary(d_mag)
#> CPC Diagnostic Summary
#> ----------------------
#> Matrices averaged : 2
#> D_CPC             : 0.5154
#> det(avg)          : 0.7975
#> Swelling ratio    : 1.547
#> 
#> Flagged edges (1 of 1):
#>   Flag     : Delta > 0.050
#>   NearZero : |Re| < 0.100 and Im < 0.950
#>  Edge   Re     Im  Delta Flag NearZero
#>  1--2 0.45 0.7179 0.1751 TRUE    FALSE
#> 
#> All edges:
#>  Edge   Re     Im  Delta Flag NearZero
#>  1--2 0.45 0.7179 0.1751 TRUE    FALSE
```

Here the average signed association is 0.45, but the local discrepancy
is approximately 0.175. The primary `Flag` is true even though
`NearZero` is false. In contrast, averaging two identical correlations
of 0.90 produces no local discrepancy.

### 4 · Four-node chain GGM with sign-heterogeneous bridge

A chain GGM $1 - 2 - 3 - 4$ is specified by its fully conditioned
partial correlations: $\rho_{12|\mathrm{rest}}=0.35$,
$\rho_{23|\mathrm{rest}}=\pm0.45$ (the bridge), and
$\rho_{34|\mathrm{rest}}=0.35$, with all other edges zero. The
corresponding correlation matrices can be obtained by inverting a
standardized precision matrix and converting the result to correlations.

``` r
K_pos <- diag(4)
K_pos[1, 2] <- K_pos[2, 1] <- -.35
K_pos[2, 3] <- K_pos[3, 2] <- -.45
K_pos[3, 4] <- K_pos[4, 3] <- -.35

K_neg <- K_pos
K_neg[2, 3] <- K_neg[3, 2] <- .45

R_pos <- cov2cor(solve(K_pos))
R_neg <- cov2cor(solve(K_neg))
dimnames(R_pos) <- dimnames(R_neg) <-
  list(paste0("V", 1:4), paste0("V", 1:4))
```

``` r
d4 <- cpc(list(R_pos, R_neg))
summary(d4)
#> CPC Diagnostic Summary
#> ----------------------
#> Matrices averaged : 2
#> D_CPC             : 0.5210
#> det(avg)          : 0.7069
#> Swelling ratio    : 1.357
#> 
#> Flagged edges (1 of 6):
#>   Flag     : Delta > 0.050
#>   NearZero : |Re| < 0.100 and Im < 0.950
#>    Edge Re     Im  Delta Flag NearZero
#>  V2--V3  0 0.8771 0.1229 TRUE     TRUE
#> 
#> All edges:
#>    Edge     Re     Im   Delta  Flag NearZero
#>  V1--V2 0.3991 0.9169 0.00000 FALSE    FALSE
#>  V1--V3 0.0000 0.9788 0.02116 FALSE    FALSE
#>  V2--V3 0.0000 0.8771 0.12294  TRUE     TRUE
#>  V1--V4 0.0000 0.9967 0.00334 FALSE    FALSE
#>  V2--V4 0.0000 0.9821 0.01788 FALSE    FALSE
#>  V3--V4 0.3500 0.9367 0.00000 FALSE    FALSE
```

The summary header reports three scalar quantities:

- **D_CPC**: the product of squared mean imaginary components across the
  sequential partial-correlation coordinates,
  $D_{\mathrm{CPC}}=\prod_{j<k}\bar{s}_{jk}^2$. This is a global summary
  of local volume contributions, not a determinant swelling measure on
  its own.
- **det(avg)**: the determinant of the Euclidean (entrywise) average
  correlation matrix $\bar{R}_E$.
- **Swelling ratio**: det(avg) / D_CPC. A value above one means that the
  determinant of the Euclidean average exceeds the global CPC volume
  summary. It is not a percentage change in independence and can be
  below one in higher dimensions.

For this example both source determinants are approximately 0.521 and
$D_{\mathrm{CPC}}$ equals their common determinant because corresponding
sequential partial correlations have equal magnitudes. The averaged
matrix has determinant approximately 0.707, a ratio of about 1.36. The
averaged matrix separates into two blocks, obscuring the bridge present
in the source GGMs.

The sequential partial correlation for V2–V3 is approximately $\pm0.480$
under the default ordering, not $\pm0.45$: the latter is the fully
conditioned GGM partial correlation. Its mean real component is zero,
its mean imaginary component is approximately 0.877, and its local
discrepancy is approximately 0.123. Both flags are true. Other
sequential coordinates may also change sign because they are not fully
conditioned network edges.

### Adjusting the diagnostic thresholds

``` r
s4 <- summary(d4, threshold_delta = 0.10,
              threshold_re = 0.10, threshold_im = 0.95)
s4
#> CPC Diagnostic Summary
#> ----------------------
#> Matrices averaged : 2
#> D_CPC             : 0.5210
#> det(avg)          : 0.7069
#> Swelling ratio    : 1.357
#> 
#> Flagged edges (1 of 6):
#>   Flag     : Delta > 0.100
#>   NearZero : |Re| < 0.100 and Im < 0.950
#>    Edge Re     Im  Delta Flag NearZero
#>  V2--V3  0 0.8771 0.1229 TRUE     TRUE
#> 
#> All edges:
#>    Edge     Re     Im   Delta  Flag NearZero
#>  V1--V2 0.3991 0.9169 0.00000 FALSE    FALSE
#>  V1--V3 0.0000 0.9788 0.02116 FALSE    FALSE
#>  V2--V3 0.0000 0.8771 0.12294  TRUE     TRUE
#>  V1--V4 0.0000 0.9967 0.00334 FALSE    FALSE
#>  V2--V4 0.0000 0.9821 0.01788 FALSE    FALSE
#>  V3--V4 0.3500 0.9367 0.00000 FALSE    FALSE
```

- `threshold_delta` (default 0.05): primary local discrepancy threshold.
- `threshold_re` (default 0.10): absolute mean real component threshold
  for the supplementary `NearZero` flag.
- `threshold_im` (default 0.95): mean imaginary component threshold for
  the supplementary `NearZero` flag.

As a benchmark, complete cancellation of two correlations of magnitude
0.30 produces a discrepancy of about 0.046. The thresholds are
descriptive starting points and can be adapted to the application. A
mean imaginary component of 0.95 corresponds to a correlation magnitude
of about 0.312 when all source magnitudes are equal; it does not
generally imply that mean absolute source correlations equal or exceed
that value.

For matrices with more than 10 variables, the summary prints only rows
satisfying `Flag` or `NearZero` by default. Use
`summary(d4, print_all_edges = TRUE)` to print the full table regardless
of matrix dimension, or retrieve the complete table with
`summary(d4)$dat`.

### 5 · Diagnostic plot

``` r
plot(d4, label = TRUE)
```

<img src="man/figures/README-chain_plot-1.png" alt="CPC diagnostic scatter plot" width="70%" />

Each point represents a sequential partial-correlation coordinate. The
x-axis is the absolute mean signed partial correlation and the y-axis is
the mean local-volume component. The solid curve is the positive-real
quarter of the unit semicircle. Its vertical distance from a point is
$\Delta_{jk}$. Points below the dashed curve exceed the local
discrepancy threshold, irrespective of their mean signed association.

To change the threshold for the plot, use
`plot(d4, threshold_delta = 0.10, label = TRUE)`. The plot and summary
use the same default threshold.

------------------------------------------------------------------------

## Weighted averaging and BMA

By default `cpc()` weights all matrices equally. Pass a `weights` vector
to use BMA model weights, importance weights, or any other non-uniform
scheme. Weights are normalised to sum to one internally, so raw model
probabilities can be passed directly.

``` r
# Suppose R_pos receives 60% of posterior weight, R_neg 30%, and a
# identity matrix 10%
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
#> V1     . 0.359 0.061 0.024
#> V2 0.359     . 0.144 0.056
#> V3 0.061 0.144     . 0.315
#> V4 0.024 0.056 0.315     .
#> 
#> Mean local-volume component (Im):
#>       V1    V2    V3    V4
#> V1     . 0.925 0.981 0.997
#> V2 0.925     . 0.889 0.984
#> V3 0.981 0.889     . 0.943
#> V4 0.997 0.984 0.943     .
#> 
#> Local CPC discrepancy (Delta):
#>       V1    V2    V3    V4
#> V1     . 0.008 0.017 0.003
#> V2 0.008     . 0.100 0.014
#> V3 0.017 0.100     . 0.006
#> V4 0.003 0.014 0.006     .
#> 
#> D_CPC           : 0.5576
#> det(avg)        : 0.7406
#> Swelling ratio  : 1.328
```

The print output shows the weight vector so it is clear the result is
not a simple average. With 60% weight on the positive-bridge network,
the real component of V2–V3 is no longer exactly zero. The local
discrepancy can nevertheless identify heterogeneity in that coordinate.
In this constructed example we know the underlying signs differ; the
discrepancy alone does not establish sign reversal.

------------------------------------------------------------------------

## Use with posterior draws (MCMC)

`cpc()` accepts a $p \times p \times N$ array directly, so posterior
samples from a Bayesian GGM can be passed without any reshaping. The
example below uses the PTSD symptom data included in the
[BGGM](https://github.com/donaldRwilliams/BGGM) package:

``` r
library(BGGM)

## Fit an exploratory Bayesian GGM (partial correlations) to PTSD symptoms
fit <- BGGM::explore(ptsd, iter = 5000)

## fit$post_samp$pcors is a p x p x iter array of posterior partial correlations
## (diagonal = 0, not 1 — use from_pcors = TRUE to bypass the Cholesky step)
d <- cpc(fit$post_samp$pcors[, , -(1:50)], from_pcors = TRUE)
summary(d)
plot(d, label = FALSE)
```

With `from_pcors = TRUE`, the supplied fully conditioned partial
correlations are embedded directly, without sequential conditioning. The
local discrepancy and both flags remain available and are
order-independent up to relabeling. The global determinant quantities
`D_cpc` and `det_avg` are not computed in this mode, because the
sequential determinant factorization does not apply.

A large local discrepancy in posterior draws indicates heterogeneity in
the posterior association. This may reflect uncertainty about its
magnitude, direction, or both, and is not in itself evidence of
heterogeneity across populations. A near-zero posterior mean with low Im
motivates inspecting the posterior distribution, including its sign
probabilities.

------------------------------------------------------------------------

## Multi-study averaging

A natural use of `cpc()` is averaging correlation matrices across
studies, with weights proportional to sample size. The
[BGGM](https://github.com/donaldRwilliams/BGGM) package includes four
PTSD symptom correlation matrices from [Fried et
al. (2018)](https://doi.org/10.1177/2167702617745092), estimated from
independent samples ($n$ = 526, 365, 926, 965).

``` r
library(BGGM)
#> Registered S3 methods overwritten by 'lme4':
#>   method               from
#>   simulate.formula     ergm
#>   simulate.formula_lhs ergm
#> Registered S3 methods overwritten by 'BFpack':
#>   method               from
#>   get_estimates.lm     bain
#>   get_estimates.t_test bain
#> Warning: replacing previous import 'S7:::=' by 'rlang:::=' when loading
#> 'GGally'
data(ptsd_cor1); data(ptsd_cor2); data(ptsd_cor3); data(ptsd_cor4)

# ptsd_cor* are data frames — convert to matrices with consistent dimnames
to_mat <- function(df) { m <- as.matrix(df); rownames(m) <- colnames(m); m }

d_ptsd <- cpc(
  list(to_mat(ptsd_cor1), to_mat(ptsd_cor2),
       to_mat(ptsd_cor3), to_mat(ptsd_cor4)),
  weights = c(526, 365, 926, 965)
)
s_ptsd <- summary(d_ptsd, print_all_edges = FALSE)
s_ptsd
#> CPC Diagnostic Summary
#> ----------------------
#> Matrices averaged : 4
#> D_CPC             : 0.0004
#> det(avg)          : 0.0009
#> Swelling ratio    : 2.337
#> 
#> No edges satisfy either flagging criterion.
#> 
#> Full edge table suppressed. 
#> Use summary(..., print_all_edges = TRUE) to display all edges.

# Counts for the two separate diagnostic criteria
sum(s_ptsd$dat$Flag)
#> [1] 0
sum(s_ptsd$dat$NearZero)
#> [1] 0
```

The global ratio compares the determinant of the sample-size-weighted
average with $D_{\mathrm{CPC}}$. The local discrepancy identifies the
coordinates that warrant closer inspection. A large global ratio does
not necessarily imply that many individual discrepancies exceed the
chosen threshold: small local differences may accumulate across
coordinates, and the two averaging operations are distinct.

The two flag counts above distinguish general local heterogeneity from
potentially concealed associations near zero. An absence of `NearZero`
flags is not evidence that all source associations have the same sign.
To determine whether a flagged discrepancy reflects magnitude
heterogeneity, sign heterogeneity, or both, inspect the corresponding
source associations under the same ordering.

``` r
plot(d_ptsd)
```

<img src="man/figures/README-ptsd_plot-1.png" alt="CPC discrepancy plot for four PTSD studies" width="70%" />

The complete table can be retrieved as `s_ptsd$dat` even when printing
of unflagged rows is suppressed. The sequential partial correlations are
not fully conditioned GGM edges; for direct comparisons of those edges,
use fully conditioned partial-correlation inputs with
`from_pcors = TRUE`.

------------------------------------------------------------------------

## Reference

Martin, S. R. & Rast, P. (in prep.). *When zero correlation is not
independence: A complex-geometric view of determinant swelling.* Target
journal: *Psychometrika.*
