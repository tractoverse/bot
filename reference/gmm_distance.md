# Distance between two GMM-valued streamlines or bundles

Computes the GMM optimal transport distance between two fibre bundles,
seen as sets of streamlines carrying a per-point Gaussian mixture model
(stored in `@point_data`, see
[`gmm_set()`](https://tractoverse.github.io/bot/reference/gmm_set.md)).

Two streamlines are compared by resampling (via
[`fiber::reparametrize()`](https://tractoverse.github.io/fiber/reference/reparametrize.html))
onto a common number of points `P = max(n_points(x), n_points(y))`, then
integrating the squared GMM-OT distance (from `ot.gmm.gmm_ot_loss`)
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
