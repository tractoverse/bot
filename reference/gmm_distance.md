# Distance between two GMM-valued streamlines or bundles

Computes the GMM optimal transport distance between two fibre bundles,
seen as sets of streamlines carrying a per-point Gaussian mixture model
(stored in `@point_data`, see
[`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.md)).

Two streamlines are compared by resampling (via
[`fiber::reparametrize()`](https://tractoverse.github.io/fiber/reference/reparametrize.html))
onto a common number of points `P = max(n_points(x), n_points(y))`, then
integrating the squared GMM-OT distance (the `ot.gmm.gmm_ot_loss` of
Delon & Desolneux, computed for all positions in one batched call)
between the two GMMs attached to each arc-length position with the
trapezoidal rule along the symmetric arc-length grid; the square root of
the integral is the distance.

When at least one of `x`, `y` is a bundle, the result is the pairwise
matrix of distances between the constituent streamlines (see
[`dist()`](https://tractoverse.github.io/bot/reference/dist.md)), not a
scalar: this makes `gmm_distance()` on bundles consistent with the
pairwise semantics of
[`dist()`](https://tractoverse.github.io/bot/reference/dist.md).

## Usage

``` r
gmm_distance(x, y, n_points = NULL, ...)
```

## Arguments

- x, y:

  A
  [`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
  or
  [`fiber::bundle`](https://tractoverse.github.io/fiber/reference/bundle.html)
  with per-point GMMs stored in `@point_data`.

- n_points:

  Optional. If given, both inputs are resampled onto exactly this many
  points regardless of their original counts.

- ...:

  Unused, for extensibility.

## Value

A single non-negative number when both `x` and `y` are streamlines;
otherwise a matrix of pairwise distances (see
[`dist()`](https://tractoverse.github.io/bot/reference/dist.md)).

## Examples

``` r
if (FALSE) { # reticulate::py_available(initialize = FALSE) && reticulate::py_module_available("ot.gmm")
sl <- fiber::streamline(cbind(
  X = seq(0, 1, length.out = 8),
  Y = seq(0, 2, length.out = 8),
  Z = seq(0, 0.5, length.out = 8)
))
covs <- array(0, c(8, 2, 3, 3))
for (i in 1:8) {
  covs[i, 1, , ] <- diag(3)
  covs[i, 2, , ] <- 2 * diag(3)
}
sl <- gmm_set(sl, covs = covs, w = c(0.5, 0.5))
gmm_distance(sl, sl)
sl2 <- gmm_set(
  fiber::streamline(cbind(
    X = seq(0, 2, length.out = 8),
    Y = seq(0, 2, length.out = 8),
    Z = seq(0, 0.5, length.out = 8)
  )),
  covs = covs, w = c(0.5, 0.5)
)
gmm_distance(sl, sl2)
}
```
