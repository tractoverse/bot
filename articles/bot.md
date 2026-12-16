# bot: GMM optimal transport between fiber bundles

## Introduction

**bot** implements statistical methods for diffusion MRI tractography
data, centered on optimal transport between fiber bundles. A *fiber
bundle* is a collection of streamlines — the paths traced by white
matter fibers — and bot models each streamline as a sequence of points
carrying a *per-point Gaussian mixture model* (GMM).

The core object is the
[`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html),
whose `@point_data` slot stores the GMM parameters. bot provides:

- [`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.md)
  to store per-point GMMs on a streamline;
- [`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md)
  to extract them back;
- [`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
  for the GMM-OT distance between two streamlines or bundles;
- [`dist()`](https://tractoverse.github.io/bot/reference/dist.md) for
  pairwise distance matrices within a bundle (optionally in parallel
  over a mizu pool);
- the
  [`mean()`](https://tractoverse.github.io/bot/reference/mean-fiber-bundle-method.md)
  method for the GMM-OT barycentric mean streamline of a bundle.

The GMM-OT distance and barycenter computations call the Gaussian
mixture module (`ot.gmm`) of the Python Optimal Transport (POT) library
through **reticulate**. The Python module is imported lazily on first
use; see
[bot-api](https://tractoverse.github.io/bot/articles/bot-api.qmd) for
setup details.

## Building a GMM-valued streamline

A streamline is a sequence of 3D points. Attaching a GMM to each point
means specifying, at every point, the number of mixture components and,
for each component, a weight and a covariance matrix. The component
*means* are implicit — every GMM is centred at its point location.

``` r

# a simple arc of 10 points
sl <- fiber::streamline(cbind(
  X = seq(0, 1, length.out = 10),
  Y = seq(0, 2, length.out = 10),
  Z = seq(0, 0.5, length.out = 10)
))

# one 2-component GMM per point: same covariance, balanced weights
covs <- array(0, c(10, 2, 3, 3))
w <- matrix(0.5, 10, 2)
for (i in 1:10) {
  covs[i, 1, , ] <- diag(3)
  covs[i, 2, , ] <- 2 * diag(3)
}
sl <- gmm_set(sl, covs = covs, w = w)
```

[`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md)
retrieves the GMMs in the form expected by the `ot.gmm` module —
`$means` (a `(P, 3)` matrix), `$covs` and `$w`:

``` r

gv <- gmm_view(sl)
str(gv, max.level = 1)
#> List of 3
#>  $ means: num [1:10, 1:3] 0 0.111 0.222 0.333 0.444 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ covs :List of 10
#>  $ w    :List of 10
```

## Distances between streamlines and bundles

The GMM-OT distance between two streamlines compares the two GMMs
attached to each arc-length position. Both streamlines are first
resampled onto a common number of points, then the squared pointwise
GMM-OT distances are integrated with the trapezoidal rule (requires the
Python `ot` module; skipped when POT is not installed):

``` r

if (reticulate::py_module_available("ot.gmm")) {
  gmm_distance(sl, sl)   # distance of a streamline to itself
}
#> [1] 1.063295e-08
```

``` r

if (reticulate::py_module_available("ot.gmm")) {
  sl2 <- fiber::streamline(cbind(
    X = seq(0, 2, length.out = 10),
    Y = seq(0, 2, length.out = 10),
    Z = seq(0, 0.5, length.out = 10)
  ))
  sl2 <- gmm_set(sl2, covs = covs, w = w)
  gmm_distance(sl, sl2)
}
#> [1] 0.9305413
```

When at least one input is a **bundle**,
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
returns the *matrix of pairwise distances* between the constituent
streamlines, consistent with
[`dist()`](https://tractoverse.github.io/bot/reference/dist.md):

``` r

if (reticulate::py_module_available("ot.gmm")) {
  b <- fiber::bundle(streamlines = list(sl, sl2))
  gmm_distance(b, sl)            # bundle vs streamline: (2, 1) matrix
  gmm_distance(b, b)             # bundle vs bundle: (2, 2) matrix
}
#>              [,1]      [,2]
#> [1,] 1.063295e-08 0.9305413
#> [2,] 9.305413e-01 0.0000000
```

## Pairwise distances with `dist()`

[`dist()`](https://tractoverse.github.io/bot/reference/dist.md) computes
the full pairwise distance matrix within a bundle, or between a bundle
and a second bundle or streamline, using
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
on every pair:

``` r

if (reticulate::py_module_available("ot.gmm")) {
  dist(b)
}
#>           1
#> 2 0.9305413
```

Pass a [mizu](https://shikokuchuo.net/mizu/) pool to distribute the
pairwise computations over parallel R workers (see
[bot-benchmark](https://tractoverse.github.io/bot/articles/bot-benchmark.qmd)
for timings):

``` r

pool <- mizu::mizu_pool(2)
dist(b, pool = pool)
mizu::mizu_pool_stop(pool)
```

## The GMM-OT mean streamline

The [`mean()`](https://rdrr.io/r/base/mean.html) method of a bundle
returns the mean streamline in the GMM-OT sense: every streamline is
resampled onto a common grid, the mean point path is the arithmetic mean
of the resampled coordinates, and at each point the per-point GMMs are
averaged with the GMM-OT barycenter (the fixed-point solver of
`ot.gmm`):

``` r

if (reticulate::py_module_available("ot.gmm")) {
  m <- mean(b)
  m
}
#> 
#> ── Object of class `fiber::streamline()` with 10 points. ──
#> 
#> • Point attributes: "gmm_k", "gmm_w_1", "gmm_w_2", "gmm_11_1", "gmm_12_1",
#>   "gmm_13_1", "gmm_22_1", "gmm_23_1", "gmm_33_1", "gmm_11_2", "gmm_12_2",
#>   "gmm_13_2", "gmm_22_2", "gmm_23_2", and "gmm_33_2"
#> • Streamline attributes: none
#> 
```

The result is a regular
[`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
carrying the barycentric GMMs in `@point_data`, so it can be used
exactly like any other streamline — compared, stored, or passed back to
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md).

## What’s next

- [bot-api](https://tractoverse.github.io/bot/articles/bot-api.qmd) —
  the developer-oriented tour of the API and of how the Python bridge
  works.
- [bot-benchmark](https://tractoverse.github.io/bot/articles/bot-benchmark.qmd)
  — a realistic benchmark of pairwise distance computation with and
  without a mizu pool.
