# Store per-point GMM parameters on a streamline

Stores the per-point Gaussian mixture models into the `@point_data` of a
[`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
using the scalar-wise storage convention of
[`gmm_view()`](https://tractoverse.github.io/bot/reference/gmm_view.md).
Means are *not* stored: the GMMs are centred at their point, so the mean
of each component is the point location itself.

## Usage

``` r
gmm_set(x, covs, w)
```

## Arguments

- x:

  A
  [`fiber::streamline`](https://tractoverse.github.io/fiber/reference/streamline.html)
  whose `@point_data` will receive the `gmm_k`, `gmm_w_*` and `gmm_*_*`
  keys.

- covs:

  Either an array of shape `(P, K, 3, 3)`, a list of `P` matrices of
  shape `(K, 3, 3)`, or a list of `P` lists of `K` covariance matrices
  of shape `(3, 3)` (one covariance per component, per point).

- w:

  Either a matrix of shape `(P, K)`, a list of `P` numeric vectors of
  component weights, or a single numeric vector shared by all points.

## Value

A copy of `x` with the GMM parameters stored in `@point_data`. Since S7
objects are copy-on-modify, the result must be assigned, e.g.
`x <- gmm_set(x, covs, w)`.
