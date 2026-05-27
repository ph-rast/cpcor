
# cpcor

**Complex Partial-Correlation Diagnostic for Determinant Swelling**

Correlation matrices are frequently averaged in psychometric and network
applications — across studies, groups, persons, time windows, or
posterior draws. Entrywise Euclidean averaging is convenient but can
artificially inflate the determinant of the resulting matrix, making it
appear closer to independence than any of the source matrices actually
were. This is *determinant swelling*.

Swelling arises whenever the source matrices differ — in the magnitude
of their partial correlations, their signs, or both. **Sign
cancellation** is the most deceptive special case: when partial
correlations of opposite sign average to zero, the result looks like an
absent edge even though neither source was close to independence. But
same-sign magnitude heterogeneity produces swelling too, as the
multi-study example below illustrates.

`cpcor` implements the *complex partial-correlation (CPC) embedding*
(Martin & Rast, in prep.) as a lightweight diagnostic. Each sequential
partial correlation $\rho$ is mapped to the point on the unit semicircle

$$z = \rho + i\sqrt{1 - \rho^2}$$

The **real part** $\bar{\rho}$ records the mean signed association. The
**imaginary part** $\bar{s} = \overline{\sqrt{1-\rho^2}}$ records the
mean local determinant contribution. Together they distinguish four
situations:

|  | $\lvert\bar{\rho}\rvert$ near zero | $\lvert\bar{\rho}\rvert$ substantial |
|----|----|----|
| $\bar{s} \approx 1$ | True near-independence: edge absent in all sources | — |
| $\bar{s} \ll 1$ | **Sign cancellation** *(flagged)*: strong but opposing sources cancel | Consistent but heterogeneous: strong edge in all sources, same direction |

The **swelling ratio** $\det(\bar{R}_E) / D_\text{CPC}$ captures both
sources of swelling. The **edge-level flags** detect only the
sign-cancellation cell — a near-zero average that conceals nontrivial
source dependence. A swelling ratio above 1 with no flagged edges
indicates magnitude heterogeneity without sign reversal.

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
| `summary(d)` | Edge-level table; flags sign-cancellation edges; reports swelling ratio |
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
#> Sign-cancellation edges (|Re| < 0.10 and Im < 0.95):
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

## Fit an exploratory Bayesian GGM (partial correlations) to PTSD symptoms
fit <- BGGM::explore(ptsd, iter = 5000)

## fit$post_samp$pcors is a p x p x iter array of posterior partial correlations
## (diagonal = 0, not 1 — use from_pcors = TRUE to bypass the Cholesky step)
d <- cpc(fit$post_samp$pcors[, , -(1:50)], from_pcors = TRUE)
summary(d)
plot(d, label = TRUE)
```

A near-zero posterior mean edge (Re $\approx$ 0) with Im $\ll$ 1
indicates that the posterior distribution spans zero — the partial
correlation is genuinely sign-uncertain across draws — rather than
concentrating near zero because the association is truly weak.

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
data(ptsd_cor1); data(ptsd_cor2); data(ptsd_cor3); data(ptsd_cor4)

# ptsd_cor* are data frames — convert to matrices with consistent dimnames
to_mat <- function(df) { m <- as.matrix(df); rownames(m) <- colnames(m); m }

d_ptsd <- cpc(
  list(to_mat(ptsd_cor1), to_mat(ptsd_cor2),
       to_mat(ptsd_cor3), to_mat(ptsd_cor4)),
  weights = c(526, 365, 926, 965)
)
summary(d_ptsd)
#> CPC Diagnostic Summary
#> ----------------------
#> Matrices averaged : 4
#> D_CPC             : 0.0004
#> det(avg)          : 0.0009
#> Swelling ratio    : 2.337
#> 
#> No sign-cancellation edges detected. Swelling (ratio 2.337) reflects
#>   magnitude heterogeneity across source matrices.
#> 
#> All edges:
#>      Edge      Re     Im  Flag
#>    X1--X2  0.6107 0.7788 FALSE
#>    X1--X3  0.6811 0.7263 FALSE
#>    X2--X3  0.2624 0.9619 FALSE
#>    X1--X4  0.5963 0.7693 FALSE
#>    X2--X4  0.2596 0.9650 FALSE
#>    X3--X4  0.2782 0.9523 FALSE
#>    X1--X5  0.4227 0.8722 FALSE
#>    X2--X5  0.1512 0.9834 FALSE
#>    X3--X5  0.1109 0.9932 FALSE
#>    X4--X5  0.2953 0.9508 FALSE
#>    X1--X6  0.4358 0.8791 FALSE
#>    X2--X6  0.2210 0.9702 FALSE
#>    X3--X6  0.1736 0.9812 FALSE
#>    X4--X6  0.2718 0.9598 FALSE
#>    X5--X6  0.4226 0.8990 FALSE
#>    X1--X7  0.2185 0.9619 FALSE
#>    X2--X7  0.0784 0.9932 FALSE
#>    X3--X7  0.1077 0.9929 FALSE
#>    X4--X7  0.1508 0.9863 FALSE
#>    X5--X7  0.2537 0.9609 FALSE
#>    X6--X7  0.1078 0.9939 FALSE
#>    X1--X8  0.3733 0.9180 FALSE
#>    X2--X8  0.1147 0.9925 FALSE
#>    X3--X8  0.0963 0.9927 FALSE
#>    X4--X8  0.2039 0.9765 FALSE
#>    X5--X8  0.1479 0.9863 FALSE
#>    X6--X8  0.1428 0.9891 FALSE
#>    X7--X8  0.1567 0.9871 FALSE
#>    X1--X9  0.3664 0.9273 FALSE
#>    X2--X9  0.1211 0.9921 FALSE
#>    X3--X9  0.1292 0.9907 FALSE
#>    X4--X9  0.1615 0.9854 FALSE
#>    X5--X9  0.1304 0.9831 FALSE
#>    X6--X9  0.1293 0.9907 FALSE
#>    X7--X9  0.1851 0.9818 FALSE
#>    X8--X9  0.4280 0.8955 FALSE
#>   X1--X10  0.2899 0.9538 FALSE
#>   X2--X10  0.0730 0.9962 FALSE
#>   X3--X10  0.0940 0.9938 FALSE
#>   X4--X10  0.1151 0.9917 FALSE
#>   X5--X10  0.1482 0.9821 FALSE
#>   X6--X10  0.0738 0.9971 FALSE
#>   X7--X10  0.1730 0.9835 FALSE
#>   X8--X10  0.2848 0.9487 FALSE
#>   X9--X10  0.3460 0.9374 FALSE
#>   X1--X11  0.4140 0.9050 FALSE
#>   X2--X11  0.1731 0.9843 FALSE
#>   X3--X11  0.1468 0.9889 FALSE
#>   X4--X11  0.1737 0.9841 FALSE
#>   X5--X11  0.0942 0.9926 FALSE
#>   X6--X11  0.0957 0.9939 FALSE
#>   X7--X11  0.0781 0.9956 FALSE
#>   X8--X11  0.3605 0.9313 FALSE
#>   X9--X11  0.2821 0.9574 FALSE
#>  X10--X11  0.1774 0.9786 FALSE
#>   X1--X12  0.4748 0.8751 FALSE
#>   X2--X12  0.4025 0.9146 FALSE
#>   X3--X12 -0.0094 0.9981 FALSE
#>   X4--X12  0.1123 0.9920 FALSE
#>   X5--X12  0.0601 0.9981 FALSE
#>   X6--X12  0.1204 0.9885 FALSE
#>   X7--X12  0.0262 0.9993 FALSE
#>   X8--X12  0.2026 0.9761 FALSE
#>   X9--X12  0.0984 0.9893 FALSE
#>  X10--X12  0.0646 0.9965 FALSE
#>  X11--X12  0.0688 0.9976 FALSE
#>   X1--X13  0.3081 0.9503 FALSE
#>   X2--X13  0.1559 0.9865 FALSE
#>   X3--X13  0.0690 0.9941 FALSE
#>   X4--X13  0.2000 0.9793 FALSE
#>   X5--X13  0.0724 0.9942 FALSE
#>   X6--X13  0.0641 0.9974 FALSE
#>   X7--X13  0.0572 0.9969 FALSE
#>   X8--X13  0.2105 0.9766 FALSE
#>   X9--X13  0.2034 0.9788 FALSE
#>  X10--X13  0.1382 0.9897 FALSE
#>  X11--X13  0.0299 0.9985 FALSE
#>  X12--X13  0.0850 0.9954 FALSE
#>   X1--X14  0.4170 0.9057 FALSE
#>   X2--X14  0.1888 0.9802 FALSE
#>   X3--X14  0.1004 0.9932 FALSE
#>   X4--X14  0.2005 0.9781 FALSE
#>   X5--X14  0.0950 0.9949 FALSE
#>   X6--X14  0.1004 0.9939 FALSE
#>   X7--X14  0.1407 0.9859 FALSE
#>   X8--X14  0.3042 0.9494 FALSE
#>   X9--X14  0.1774 0.9812 FALSE
#>  X10--X14  0.0998 0.9938 FALSE
#>  X11--X14  0.0856 0.9951 FALSE
#>  X12--X14  0.1735 0.9819 FALSE
#>  X13--X14  0.1607 0.9859 FALSE
#>   X1--X15  0.4039 0.9087 FALSE
#>   X2--X15  0.1856 0.9820 FALSE
#>   X3--X15  0.1611 0.9825 FALSE
#>   X4--X15  0.2009 0.9778 FALSE
#>   X5--X15  0.1136 0.9925 FALSE
#>   X6--X15  0.1636 0.9856 FALSE
#>   X7--X15  0.0803 0.9942 FALSE
#>   X8--X15  0.1465 0.9887 FALSE
#>   X9--X15  0.2099 0.9762 FALSE
#>  X10--X15  0.0653 0.9962 FALSE
#>  X11--X15  0.0630 0.9965 FALSE
#>  X12--X15  0.1192 0.9911 FALSE
#>  X13--X15  0.2114 0.9766 FALSE
#>  X14--X15  0.1598 0.9850 FALSE
#>   X1--X16  0.4347 0.8966 FALSE
#>   X2--X16  0.2260 0.9726 FALSE
#>   X3--X16  0.1377 0.9865 FALSE
#>   X4--X16  0.2500 0.9652 FALSE
#>   X5--X16  0.0801 0.9949 FALSE
#>   X6--X16  0.1702 0.9811 FALSE
#>   X7--X16  0.0796 0.9960 FALSE
#>   X8--X16  0.2000 0.9794 FALSE
#>   X9--X16  0.1942 0.9797 FALSE
#>  X10--X16  0.0442 0.9986 FALSE
#>  X11--X16 -0.0278 0.9983 FALSE
#>  X12--X16  0.0870 0.9909 FALSE
#>  X13--X16  0.2248 0.9703 FALSE
#>  X14--X16  0.1655 0.9812 FALSE
#>  X15--X16  0.2857 0.9465 FALSE
```

The swelling ratio is non-trivial — the sample-size-weighted average
looks noticeably more independent than the source matrices — yet no
edges are flagged. Every Re component is positive and every Im component
is near 1, meaning the PTSD symptom partial correlations are consistent
in sign across all four studies. The swelling arises from **magnitude
heterogeneity**: the source networks differ in how strong their partial
correlations are, not in their direction.

For an analyst this result has a clear practical implication: the
averaged network underrepresents the dependencies that were present in
each source study. The average is not wrong about direction — all edges
point the same way — but it is too weak. Reporting the swelling ratio
alongside the averaged network quantifies by how much. If the ratio is
large enough to matter substantively, the right response is to examine
the spread of partial correlations across studies directly (e.g., by
inspecting individual networks or reporting per-study effect sizes)
rather than relying on the average alone.

The situation is more serious when edges are flagged — that is, when
$|\bar{\rho}| \approx 0$ and $\bar{s} \ll 1$. Here the average is not
merely attenuated; it is actively misleading. A near-zero average edge
looks like an absent edge, yet the low Im value reveals that the source
studies each contained nontrivial dependence at that location. In this
case the analyst should return to the original studies: the flagged edge
carried real structure in each source, and understanding why the sign
differed across studies — different populations, measurement conditions,
or model specifications — is more informative than any single averaged
network could be.

------------------------------------------------------------------------

## Reference

Martin, S. R. & Rast, P. (in prep.). *When zero correlation is not
independence: A complex-geometric view of determinant swelling.* Target
journal: *Psychometrika.*
